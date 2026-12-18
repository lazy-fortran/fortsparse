// The differentiable CUDA SPD solve of fortsparse_spd_solve_op against
// independent relations, on device arrays and a non-default stream:
//   value:  residual ||A x - b|| / (||A|| ||x|| + ||b||) at rounding level
//   JVP:    dx against central differences of two value calls
//   VJP:    adjoint identity <x_bar, dx> = <v_bar, dv> + <b_bar, db>
//   status: indefinite matrix 3, wrong extents 1, host values 1
//   repeat: repeated calls agree to rounding; they need not agree in every
//           bit, because the factorization adds some updates atomically
// A is the 5-point Laplacian on a 30 x 30 grid with a diagonal of at least 4.1,
// given by its lower triangle.
#include <cuda_runtime.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "fortsparse_spd_solve_op.h"

namespace {
int failures = 0;
char message[256];
cudaStream_t stream;

void expect(bool ok, const char *what)
{
    if (!ok) {
        std::printf("FAIL: %s\n", what);
        ++failures;
    }
}

void need(int code, const char *what)
{
    if (code) {
        std::printf("FAIL: %s returned %d: %s\n", what, code, message);
        std::exit(1);
    }
}

struct Device {
    double *ptr = nullptr;
    size_t n;
    explicit Device(const std::vector<double> &h) : n(h.size())
    {
        cudaMalloc(&ptr, 8 * n);
        cudaMemcpy(ptr, h.data(), 8 * n, cudaMemcpyHostToDevice);
    }
    explicit Device(size_t count) : n(count) { cudaMalloc(&ptr, 8 * n); }
    ~Device() { cudaFree(ptr); }
    std::vector<double> host() const
    {
        std::vector<double> h(n);
        cudaStreamSynchronize(stream);
        cudaMemcpy(h.data(), ptr, 8 * n, cudaMemcpyDeviceToHost);
        return h;
    }
};

struct Lower {
    int n;
    std::vector<int32_t> col_ptr, rows;
    std::vector<double> values;
};

Lower laplacian(int m)
{
    Lower a{m * m, {0}, {}, {}};
    for (int j = 0; j < a.n; ++j) {
        const int x = j % m, y = j / m;
        a.rows.push_back(j);
        a.values.push_back(4.6 + 0.5 * std::sin(0.3 * j));
        if (x + 1 < m) { a.rows.push_back(j + 1); a.values.push_back(-1.0); }
        if (y + 1 < m) { a.rows.push_back(j + m); a.values.push_back(-1.0); }
        a.col_ptr.push_back(int32_t(a.rows.size()));
    }
    return a;
}

// y = A x with A given by its lower triangle.
std::vector<double> multiply(const Lower &a, const std::vector<double> &v,
                             const std::vector<double> &x)
{
    std::vector<double> y(a.n, 0.0);
    for (int j = 0; j < a.n; ++j)
        for (int p = a.col_ptr[j]; p < a.col_ptr[j + 1]; ++p) {
            const int i = a.rows[p];
            y[i] += v[p] * x[j];
            if (i != j) y[j] += v[p] * x[i];
        }
    return y;
}

double dot(const std::vector<double> &a, const std::vector<double> &b)
{
    double s = 0;
    for (size_t k = 0; k < a.size(); ++k) s += a[k] * b[k];
    return s;
}

double norm(const std::vector<double> &a) { return std::sqrt(dot(a, a)); }

// Largest difference relative to the largest entry of `want`.
double differ(const std::vector<double> &got, const std::vector<double> &want)
{
    double d = 0, w = 0;
    for (size_t k = 0; k < got.size(); ++k) {
        d = std::fmax(d, std::fabs(got[k] - want[k]));
        w = std::fmax(w, std::fabs(want[k]));
    }
    return d / w;
}

std::vector<double> solve(int64_t plan, const Lower &a, const std::vector<double> &v,
                          const std::vector<double> &b)
{
    Device V(v), B(b), X(a.n);
    const int64_t ints[] = {plan, a.n, int64_t(v.size())};
    void *in[] = {V.ptr, B.ptr}, *out[] = {X.ptr};
    need(fortsparse_spd_solve_value(ints, in, out, stream, message, sizeof message), "value");
    return X.host();
}
}  // namespace

int main()
{
    cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking);
    const Lower a = laplacian(30);
    const int n = a.n;
    const size_t nnz = a.values.size();
    int64_t plan = 0;
    need(fortsparse_spd_plan_create(n, nnz, a.col_ptr.data(), a.rows.data(), 0, &plan,
                                    message, sizeof message), "plan_create");

    std::vector<double> b(n), db(n), dv(nnz), xbar(n);
    for (int i = 0; i < n; ++i) {
        b[i] = std::cos(0.1 * i);
        db[i] = std::sin(0.37 * i);
        xbar[i] = 0.5 - std::cos(0.23 * i);
    }
    for (size_t k = 0; k < nnz; ++k) dv[k] = 0.3 * std::sin(0.71 * k);

    // Value: residual against the host product.
    const std::vector<double> x = solve(plan, a, a.values, b);
    std::vector<double> r = multiply(a, a.values, x);
    for (int i = 0; i < n; ++i) r[i] -= b[i];
    double anorm = 0;
    for (double v : a.values) anorm = std::fmax(anorm, std::fabs(v));
    const double backward = norm(r) / (8 * anorm * norm(x) + norm(b));
    std::printf("value: backward error %.2e\n", backward);
    expect(backward < 1e-15, "value residual");

    // JVP against central differences.
    Device V(a.values), B(b), DV(dv), DB(db), X(n), DX(n), XB(xbar), VB(nnz), BB(n);
    const int64_t ints[] = {plan, n, int64_t(nnz)};
    void *in[] = {V.ptr, B.ptr}, *tan[] = {DV.ptr, DB.ptr}, *out[] = {X.ptr},
         *dout[] = {DX.ptr}, *cot[] = {XB.ptr}, *adj[] = {VB.ptr, BB.ptr};
    need(fortsparse_spd_solve_jvp(ints, in, tan, out, dout, stream, message, sizeof message),
         "jvp");
    const std::vector<double> dx = DX.host();
    const double h = 1e-6;
    std::vector<double> vp(a.values), vm(a.values), bp(b), bm(b);
    for (size_t k = 0; k < nnz; ++k) { vp[k] += h * dv[k]; vm[k] -= h * dv[k]; }
    for (int i = 0; i < n; ++i) { bp[i] += h * db[i]; bm[i] -= h * db[i]; }
    const std::vector<double> xp = solve(plan, a, vp, bp), xm = solve(plan, a, vm, bm);
    double fd_err = 0;
    for (int i = 0; i < n; ++i) fd_err = std::fmax(fd_err, std::fabs((xp[i] - xm[i]) / (2 * h) - dx[i]));
    fd_err /= norm(dx) / std::sqrt(double(n));
    std::printf("jvp: central-difference error %.2e (relative to rms dx)\n", fd_err);
    expect(fd_err < 1e-7, "jvp against central differences");
    expect(differ(X.host(), x) < 1e-14, "jvp value equals value");

    // VJP: adjoint identity.
    need(fortsparse_spd_solve_vjp(ints, in, cot, adj, stream, message, sizeof message), "vjp");
    const std::vector<double> vb = VB.host(), bb = BB.host();
    const double lhs = dot(xbar, dx), rhs = dot(vb, dv) + dot(bb, db);
    double scale = 0;
    for (int i = 0; i < n; ++i) scale += std::fabs(xbar[i] * dx[i]);
    std::printf("vjp: adjoint identity %.17g vs %.17g\n", lhs, rhs);
    expect(std::fabs(lhs - rhs) < 1e-12 * scale, "vjp adjoint identity");

    // Repeated calls agree to rounding.
    need(fortsparse_spd_solve_vjp(ints, in, cot, adj, stream, message, sizeof message), "vjp");
    std::printf("vjp repeated: largest relative change %.2e, %.2e\n", differ(VB.host(), vb),
                differ(BB.host(), bb));
    expect(differ(VB.host(), vb) < 1e-14 && differ(BB.host(), bb) < 1e-14, "vjp repeatable");

    // Statuses.
    std::vector<double> indefinite(a.values);
    indefinite[0] = -4.0;
    {
        Device I(indefinite);
        void *bad[] = {I.ptr, B.ptr};
        expect(fortsparse_spd_solve_value(ints, bad, out, stream, message, sizeof message) == 3,
               "indefinite matrix is status 3");
    }
    const int64_t wrong[] = {plan, n - 1, int64_t(nnz)};
    expect(fortsparse_spd_solve_value(wrong, in, out, stream, message, sizeof message) == 1 &&
               std::strstr(message, "n and nnz") != nullptr, "wrong extent is status 1");
    std::vector<double> host_values(a.values);
    void *host_in[] = {host_values.data(), B.ptr};
    expect(fortsparse_spd_solve_value(ints, host_in, out, stream, message, sizeof message) == 1,
           "host values are status 1");
    // After an indefinite matrix the next valid call factors again.
    expect(differ(solve(plan, a, a.values, b), x) < 1e-14,
           "recovers after a failed factorization");

    size_t required = 0;
    expect(fortsparse_spd_solve_describe(nullptr, 0, &required) == 1, "describe size");
    std::vector<char> text(required);
    expect(fortsparse_spd_solve_describe(text.data(), required, &required) == 0 &&
               std::strstr(text.data(), "device cuda\nint plan\nint n\nint nnz\n"), "describe");

    need(fortsparse_spd_plan_destroy(plan), "plan_destroy");
    cudaStreamDestroy(stream);
    if (failures == 0) std::puts("test_fortsparse_spd_solve_op: passed");
    return failures ? 1 : 0;
}
