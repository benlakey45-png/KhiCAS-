#ifndef CHEM_CORE_H
#define CHEM_CORE_H
/* Portable chemistry core: no OS calls. Output is '\n'-separated lines. */
#ifdef __cplusplus
extern "C" {
#endif
int chem_run(const char *in, char *out, int outsz);     /* name<->formula + moles/particles */
int chem_nomen(const char *in, char *out, int outsz);   /* name<->formula + composition, EN, bond type */
int chem_element(const char *in, char *out, int outsz); /* element card: symbol, name or Z */
#ifdef __cplusplus
}
#endif
#endif
