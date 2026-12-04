---
title: Licensing
---

fortsparse is MIT licensed. The library links only permissively licensed code,
so static or dynamic linking imposes no copyleft obligation.

| Component | Licence | Where |
| --- | --- | --- |
| fortsparse library | MIT | `src/`, `include/` |
| AMD ordering, port of SuiteSparse AMD | BSD 3-clause | `src/native/fortsparse_amd_kernel.inc`, [notice](|url|/page/licenses/AMD-LICENSE.txt), [provenance](|url|/page/licenses/AMD-provenance.md) |
| Nested dissection, port of METIS 5.2.1 and GKlib | Apache 2.0 | `src/native/fortsparse_nd*.f90`, [METIS](|url|/page/licenses/METIS-LICENSE.txt), [GKlib](|url|/page/licenses/GKlib-LICENSE.txt), [provenance](|url|/page/licenses/METIS-provenance.md) |
| SuperLU backend, optional | BSD | fetched by CMake |
| MUMPS backend, optional | CeCILL-C | linked in process |
| UMFPACK helper, optional | GPL | separate executable `helper/` |
| UMFPACK benchmark comparator, optional | GPL-2.0-or-later | `bench/native_families/umfpack_direct/` |
| FreeFem plugin, optional | LGPL headers | `plugins/freefem/` |

## UMFPACK helper

`helper/fortsparse_umfpack_helper.c` links UMFPACK and is GPL. The library
talks to it across a process boundary over shared memory and named semaphores,
which keeps the GPL confined to the helper binary ([design](../developer/design.html#the-mitgpl-boundary)).
A build without `FORTSPARSE_ENABLE_UMFPACK_IPC` produces no GPL code.

## MUMPS

MUMPS is CeCILL-C, a weak copyleft licence of the LGPL family. fortsparse
contains no MUMPS source. Only the MIT shim includes its public header. A
build that redistributes MUMPS keeps it under CeCILL-C. A build with
`FORTSPARSE_ENABLE_MUMPS=OFF` carries no such term.

## FreeFem plugin

The optional FreeFem module includes FreeFem SDK headers under their LGPL
terms. It is a separate module, off by default, and adds no FreeFem code to
the library ([plugin README](https://github.com/lazy-fortran/fortsparse/blob/main/plugins/freefem/README.md)).
