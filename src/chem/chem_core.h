#ifndef CHEM_CORE_H
#define CHEM_CORE_H
/* Portable chemistry core: no OS calls. Output is '\n'-separated lines. */
#ifdef __cplusplus
extern "C" {
#endif
int chem_run(const char *in, char *out, int outsz);
#ifdef __cplusplus
}
#endif
#endif
