/* Host-side harness: one query per line on stdin; first arg picks the tool
   (run|nomen|element, default run). Prints the output then a line "--". */
#include <stdio.h>
#include <string.h>
#include "../src/chem/chem_core.h"
int main(int argc,char**argv){
  char line[200], out[1500];
  int mode=(argc>1&&!strcmp(argv[1],"nomen"))?1:(argc>1&&!strcmp(argv[1],"element"))?2:0;
  while (fgets(line,sizeof line,stdin)){
    line[strcspn(line,"\n")]=0;
    if(mode==1)chem_nomen(line,out,sizeof out); else if(mode==2)chem_element(line,out,sizeof out); else chem_run(line,out,sizeof out);
    printf("%s\n--\n",out);
  }
  return 0;
}
