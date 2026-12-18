/* The shared fortsparse_spd_solve_op library has no code of its own: it
 * holds the whole static fortsparse library, whose CUDA SPD solve operation
 * Python loads through fortad. */
int fsparse_spd_solve_op_library_marker(void) { return 0; }
