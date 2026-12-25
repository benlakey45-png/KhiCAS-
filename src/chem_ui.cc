// Chem tool screen: name <-> formula, molar mass, moles/particles.
// The logic lives in chem/chem_core.c (portable C, unit-tested on the host).
#include "chem/chem_core.h"
#include "console.h"
#include "k_csdk.h"
#include <string>
#include <string.h>

#define CHEM_COLS 38
#define CHEM_ROWS 8

static void chem_wrap(const char * out,char lines[][CHEM_COLS+1],int & n,int maxn){
  n=0;
  while (*out && n<maxn){
    int k=0;
    while (out[k] && out[k]!='\n' && k<CHEM_COLS) ++k;
    memcpy(lines[n],out,k); lines[n][k]=0; ++n;
    out+=k;
    if (*out=='\n') ++out;
  }
}

// Returns when the user leaves with EXIT.
void chem_screen(){
  static std::string s;
  static char out[700];
  static char lines[24][CHEM_COLS+1];
  for (;;){
    int r=inputline("name/formula [g | 6e23]","CHEM:",s,false);
    if (r!=KEY_CTRL_EXE || s.empty())
      return;
    chem_run(s.c_str(),out,sizeof(out));
    int n,top=0;
    chem_wrap(out,lines,n,24);
    for (;;){
      os_fill_rect(0,STATUS_AREA_PX,LCD_WIDTH_PX,LCD_HEIGHT_PX-STATUS_AREA_PX,SDK_WHITE);
      for (int i=0;i<CHEM_ROWS && top+i<n;++i)
        os_draw_string_medium(4,STATUS_AREA_PX+4+i*20,SDK_BLACK,SDK_WHITE,lines[top+i],false);
      os_draw_string_medium(4,LCD_HEIGHT_PX-40,SDK_BLACK,SDK_WHITE,"EXE: new query    EXIT: back",false);
      int key;
      ck_getkey(&key);
      if (key==KEY_CTRL_UP && top>0) --top;
      else if (key==KEY_CTRL_DOWN && top+CHEM_ROWS<n) ++top;
      else if (key==KEY_CTRL_EXIT || key==KEY_CTRL_AC) return;
      else if (key==KEY_CTRL_EXE) break;
    }
  }
}
