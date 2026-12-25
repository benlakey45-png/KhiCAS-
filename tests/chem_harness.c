/* Host-side harness: reads one query per line from stdin, prints the chem_run
   output followed by a line "--". Used by test_chem_core.py. */
#include <stdio.h>
#include <string.h>
#include "../src/chem/chem_core.h"
int main(void){
  char line[200], out[700];
  while (fgets(line,sizeof line,stdin)){
    line[strcspn(line,"\n")]=0;
    chem_run(line,out,sizeof out);
    printf("%s\n--\n",out);
  }
  return 0;
}
