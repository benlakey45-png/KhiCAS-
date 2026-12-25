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
// mode 0: nomenclature, 1: element, 2: moles
void chem_screen(int mode){
  static std::string s[3];
  static char out[1500];
  static char lines[40][CHEM_COLS+1];
  static const char * const hint[3]={"name or formula  (h2so4, iron(III) oxide)","symbol, name or Z  (fe, iron, 26)","formula [g | 6e23]  (h2so4 49)"};
  static const char * const label[3]={"NOMEN:","ELEM:","MOLES:"};
  if (mode<0 || mode>2) mode=0;
  s[mode].clear();
  for (;;){
    int r=inputline(hint[mode],label[mode],s[mode],false);
    if (r!=KEY_CTRL_EXE || s[mode].empty())
      return;
    if (mode==0) chem_nomen(s[mode].c_str(),out,sizeof(out));
    else if (mode==1) chem_element(s[mode].c_str(),out,sizeof(out));
    else chem_run(s[mode].c_str(),out,sizeof(out));
    int n,top=0;
    chem_wrap(out,lines,n,40);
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
