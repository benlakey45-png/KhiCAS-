#include <string.h>
#include "chem_core.h"
#include "chem_data.h"
#include "chem_elem.h"

#define AVO 6.022e23f

/* ---------- output buffer ---------- */
static char *ob; static int ocap, olen;
static void pc(char c){ if(olen<ocap-1){ ob[olen++]=c; ob[olen]=0; } }
static void ps(const char*s){ while(*s) pc(*s++); }
static void nl(void){ pc('\n'); }
static void pint(long v){ char t[12]; int n=0; if(v<0){pc('-');v=-v;} if(!v)t[n++]='0'; while(v){t[n++]='0'+v%10;v/=10;} while(n)pc(t[--n]); }
/* fixed with d decimals */
static void pfix(float v,int d){
  long ip; int i; float p=1,f;
  if(v<0){pc('-');v=-v;}
  for(i=0;i<d;i++)p*=10;
  v=v*p+0.5; ip=(long)(v/p); f=v-(float)ip*p;
  pint(ip); if(d>0){ long fr=(long)f; char t[8]; pc('.'); for(i=d-1;i>=0;i--){t[i]='0'+fr%10;fr/=10;} for(i=0;i<d;i++)pc(t[i]); }
}
/* 4 significant figures, plain if 0.01<=v<1e6 else scientific */
static void psig(float v){
  int e=0; float m;
  if(v==0){ps("0");return;}
  if(v<0){pc('-');v=-v;}
  if(v>=0.01&&v<1e6){
    int d=3; if(v>=10)d=2; if(v>=100)d=1; if(v>=1000)d=0;
    if(v<1)d=4;
    if(v<0.1)d=5;
    pfix(v,d); return;
  }
  m=v;
  while(m>=10){m/=10;e++;}
  while(m<1){m*=10;e--;}
  if(m>=9.9995){m=1;e++;}
  pfix(m,3); pc('e'); pint(e);
}

/* ---------- string helpers ---------- */
#define MAXS 64
static int isup(int c){return c>='A'&&c<='Z';}
static int islo(int c){return c>='a'&&c<='z';}
static int isdg(int c){return c>='0'&&c<='9';}

/* normalise a name: lowercase, parens->space, collapse spaces */
static void norm(const char*s,char*r){
  int sp=1,n=0;
  for(;*s&&n<MAXS-2;s++){
    char c=*s; if(c=='('||c==')'||c==' ')c=' ';
    if(isup(c))c+=32;
    if(c==' '){sp=1;continue;}
    if(sp&&n)r[n++]=' ';
    sp=0; r[n++]=c;
  }
  r[n]=0;
}
static int nwords(const char*t){int n=0,i; if(!*t)return 0; n=1; for(i=0;t[i];i++)if(t[i]==' ')n++; return n;}
static void word(const char*t,int k,char*w){
  int c=0,n=0;
  for(;*t;t++){ if(*t==' '){c++;continue;} if(c==k)w[n++]=*t; }
  w[n]=0;
}
static int starts(const char*s,const char*p){return strncmp(s,p,strlen(p))==0;}
static int ends(const char*s,const char*p){int a=strlen(s),b=strlen(p);return a>=b&&!strcmp(s+a-b,p);}

/* ---------- elements ---------- */
static int z_sym(const char*s,int n){
  int z;
  for(z=1;z<=118;z++) if((int)strlen(ZSYM[z])==n&&!strncmp(ZSYM[z],s,n))return z;
  return 0;
}
static int z_name_ci(const char*w){
  int z;
  if(!strcmp(w,"aluminium"))w="aluminum";
  else if(!strcmp(w,"caesium"))w="cesium";
  else if(!strcmp(w,"sulphur"))w="sulfur";
  if(!*w)return 0;
  for(z=1;z<=118;z++) if(ZNAM[z][0]==w[0]&&!strcmp(ZNAM[z],w))return z;
  return 0;
}
/* parse number at s[k]; returns value (1 if none), updates *k */
static int num(const char*s,int*k){
  int v=0,got=0;
  while(isdg(s[*k])){v=v*10+s[*k]-'0';got=1;(*k)++;}
  return got?v:1;
}
/* parse element symbol at s[k]; returns z (0 none), updates *k */
static int at(const char*s,int*k){
  int z;
  if(!isup(s[*k]))return 0;
  if(islo(s[*k+1])){ z=z_sym(s+*k,2); if(z){*k+=2;} return z; }
  z=z_sym(s+*k,1); if(z)(*k)++; return z;
}

/* ---------- molar mass ---------- */
static float grp(const char*s){
  float tots[6]={0,0,0,0,0,0}; int d=0,k=0;
  while(s[k]){
    if(s[k]=='('){ d++; if(d>4)return -1; tots[d]=0; k++; }
    else if(s[k]==')'){
      int m; if(d==0)return -1; k++; m=num(s,&k);
      tots[d-1]+=tots[d]*m; d--;
    } else {
      int z=at(s,&k),m; if(!z)return -1;
      m=num(s,&k); tots[d]+=ZMAS[z]*m;
    }
  }
  if(d)return -1;
  return tots[0];
}
static float seg(const char*t,int first){
  int st=0,mu=1; float r;
  if(!first){ mu=num(t,&st); }
  if(!t[st])return -1;
  r=grp(t+st); if(r<=0)return -1;
  return r*mu;
}
static float fmass(const char*s){
  char cur[MAXS]; int n=0,first=1,k; float tot=0,m;
  for(k=0;;k++){
    char c=s[k];
    if(c=='.'||c==0){
      cur[n]=0; m=seg(cur,first); if(m<0)return -1;
      tot+=m; n=0; first=0; if(!c)break;
    } else if(n<MAXS-1) cur[n++]=c;
  }
  return tot;
}

/* ---------- result record ---------- */
typedef struct { int ok; char f[MAXS], nm[MAXS], kind[16], info[MAXS]; } R;
static R mk(const char*f,const char*nm,const char*kind,const char*info){
  R r; r.ok=1; strncpy(r.f,f,MAXS-1); r.f[MAXS-1]=0; strncpy(r.nm,nm,MAXS-1); r.nm[MAXS-1]=0;
  strncpy(r.kind,kind,15); r.kind[15]=0; strncpy(r.info,info,MAXS-1); r.info[MAXS-1]=0; return r;
}
static R bad(void){ R r; memset(&r,0,sizeof r); return r; }
static void cat(char*d,const char*s){ strncat(d,s,MAXS-1-strlen(d)); }
static void catn(char*d,int v){ char t[12]; int n=0; if(!v)t[n++]='0'; while(v){t[n++]='0'+v%10;v/=10;} while(n){char c[2]={t[--n],0};cat(d,c);} }
static int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}

/* ---------- acids ---------- */
static int stem_eq(const char*stem,int sl,const char*base,int bl){
  /* base without suffix compare with stem, accepting sulfur/phosphor */
  if(sl==bl&&!strncmp(stem,base,bl))return 1;
  if(bl==4&&!strncmp(base,"sulf",4)&&sl==6&&!strncmp(stem,"sulfur",6))return 1;
  if(bl==6&&!strncmp(base,"phosph",6)&&sl==8&&!strncmp(stem,"phosphor",8))return 1;
  return 0;
}
static int acid_f(const char*w,char*f){
  int n=strlen(w),k; const char*tail="";const char*stm;int sl=0;
  if(!strcmp(w,"hydrocyanic")){strcpy(f,"HCN");return 1;}
  if(n>7&&starts(w,"hydro")&&ends(w,"ic")){
    stm=w+5; sl=n-7;
    for(k=0;k<NA;k++) if(ZAB[k]){
      int bl=strlen(ZAN[k])-3;
      if(stem_eq(stm,sl,ZAN[k],bl)){
        strcpy(f,"H"); f[1]=0; if(ZAC[k]>1)catn(f,ZAC[k]); cat(f,ZAS[k]); return 1;
      }
    }
    return 0;
  }
  if(n>3&&ends(w,"ic")){tail="ate";sl=n-2;}
  else if(n>4&&ends(w,"ous")){tail="ite";sl=n-3;}
  else return 0;
  for(k=0;k<NP;k++){
    int pl=strlen(ZPN[k]);
    if(ends(ZPN[k],tail)&&stem_eq(w,sl,ZPN[k],pl-3)){
      strcpy(f,"H"); if(ZPC[k]>1)catn(f,ZPC[k]); cat(f,ZPF[k]); return 1;
    }
  }
  return 0;
}

/* ---------- prefix element / anion ---------- */
static int pxel(const char*w,int*cnt){
  int z=z_name_ci(w),k,v;
  if(z){*cnt=1;return z;}
  for(k=0;k<10;k++)for(v=0;v<2;v++){
    int pl=strlen(ZPX[k])-v;
    if((int)strlen(w)>pl&&!strncmp(w,ZPX[k],pl)){ z=z_name_ci(w+pl); if(z){*cnt=k+1;return z;} }
  }
  return 0;
}
static int pxan(const char*w,int*cnt){
  int k,v,j;
  for(k=0;k<NA;k++)if(!strcmp(ZAN[k],w)){*cnt=1;return k;}
  for(k=0;k<10;k++)for(v=0;v<2;v++){
    int pl=strlen(ZPX[k])-v;
    if((int)strlen(w)>pl&&!strncmp(w,ZPX[k],pl)){
      const char*rest=w+pl;
      for(j=0;j<NA;j++){
        if(!strcmp(ZAN[j],rest)){*cnt=k+1;return j;}
        if(!strncmp(ZAN[j],"o",1)&&!strcmp(ZAN[j]+1,rest)){*cnt=k+1;return j;}
      }
    }
  }
  return -1;
}
static void lowername(int z,char*b){strcpy(b,ZNAM[z]);}

/* ---------- name -> formula ---------- */
static R n2c(const char*s){
  char t[MAXS],w1[MAXS],wl[MAXS],w2[MAXS],wa[MAXS],f[MAXS],nm[MAXS],info[MAXS],sy[8],cn[MAXS];
  int n,k,cch=0,rv=0,ia=1,poly=0,ach=0,g,nc,na,z;
  const char*fa="";
  norm(s,t);
  if(!strcmp(t,"ethanoic acid"))strcpy(t,"acetic acid");
  n=nwords(t); if(!n)return bad();
  for(k=0;k<NS;k++)if(!strcmp(t,ZSN[k]))return mk(ZSF[k],ZSN[k],"covalent","common name");
  word(t,0,w1); word(t,n-1,wl);
  if(n>1&&!strcmp(wl,"acid")){
    if(n!=2||!acid_f(w1,f))return bad();
    strcpy(nm,w1); cat(nm," acid");
    return mk(f,nm,"acid",starts(w1,"hydro")?"binary acid":"oxyacid");
  }
  sy[0]=0; strcpy(cn,w1);
  if(!strcmp(w1,"ammonium")){strcpy(sy,"NH4");cch=1;}
  else{
    z=z_name_ci(w1);
    if(z&&ZCHG[z]>0){strcpy(sy,ZSYM[z]);cch=ZCHG[z];lowername(z,cn);}
  }
  if(sy[0]){
    word(t,1,w2);
    if(n>2&&strcmp(w2,"hydrogen")&&strcmp(w2,"dihydrogen")){
      for(k=0;k<8;k++)if(!strcmp(ZRL[k],w2))rv=k+1;
      if(rv)ia=2;
    }
    if(n<=ia)return bad();
    if(cch==9){ if(!rv){R r=bad();r.ok=2;return r;} cch=rv; }
    else if(rv&&rv!=cch)return bad();
    word(t,ia,wa);
    for(k=ia+1;k<n;k++){ char x[MAXS]; word(t,k,x); cat(wa," "); cat(wa,x); }
    fa="";
    for(k=0;k<NP;k++)if(!strcmp(ZPN[k],wa)){fa=ZPF[k];ach=ZPC[k];poly=1;}
    if(!*fa)for(k=0;k<NA;k++)if(!strcmp(ZAN[k],wa)){fa=ZAS[k];ach=ZAC[k];}
    if(!*fa)return bad();
    g=gcd(cch,ach); nc=ach/g; na=cch/g;
    strcpy(f,sy);
    if(nc>1){ if(!strcmp(sy,"NH4"))strcpy(f,"(NH4)"); catn(f,nc); }
    if(na>1&&poly){ cat(f,"("); cat(f,fa); cat(f,")"); catn(f,na); }
    else{ cat(f,fa); if(na>1)catn(f,na); }
    strcpy(nm,cn);
    if(rv){ cat(nm,"("); cat(nm,ZRU[rv-1]); cat(nm,")"); }
    cat(nm," ");
    /* anion name */
    { int ai=-1; for(k=0;k<NP;k++)if(!strcmp(ZPN[k],wa))ai=k;
      if(ai>=0)cat(nm,ZPN[ai]); else cat(nm,wa); }
    strcpy(info,sy); cat(info," "); catn(info,cch); cat(info,"+  "); cat(info,fa); cat(info," "); catn(info,ach); cat(info,"-");
    return mk(f,nm,"ionic",info);
  }
  if(n!=2)return bad();
  { int c1=1,c2=1,a,b; char out[MAXS];
    word(t,1,w2);
    a=pxel(w1,&c1); b=pxan(w2,&c2);
    if(!a||b<0)return bad();
    if(!strcmp(w1,"hydrogen")&&!strcmp(ZAN[b],w2))c1=ZAC[b];
    strcpy(out,ZSYM[a]); if(c1>1)catn(out,c1); cat(out,ZAS[b]); if(c2>1)catn(out,c2);
    strcpy(nm,w1); cat(nm," "); cat(nm,w2);
    return mk(out,nm,"covalent","nonmetal + nonmetal");
  }
}
static R n2f(const char*s){
  char t[MAXS],wl[MAXS]; int n,k,h=0,L;
  norm(s,t); n=nwords(t); word(t,n-1,wl); L=strlen(wl);
  if(n>1&&L>7&&ends(wl,"hydrate")){
    char px[16]; R r; char f[MAXS],nm[MAXS],base[MAXS];
    memcpy(px,wl,L-7); px[L-7]=0;
    for(k=0;k<10;k++)if(!strcmp(ZPX[k],px))h=k+1;
    if(!h)return bad();
    memcpy(base,t,strlen(t)-L-1); base[strlen(t)-L-1]=0;
    r=n2c(base); if(r.ok!=1)return bad();
    strcpy(f,r.f); cat(f,"."); catn(f,h); cat(f,"H2O");
    strcpy(nm,r.nm); cat(nm," "); cat(nm,wl);
    return mk(f,nm,r.kind,r.info);
  }
  return n2c(s);
}

/* ---------- formula -> name ---------- */
static R f2i(const char*s){
  int n=strlen(s),pos=0,c1=1,cch=0,z1=0,k,r,ach=0,ca=1,poly=0;
  char sy[8],cn[24],rest[MAXS],fa[16],nm2[24],nm[MAXS],info[MAXS];
  sy[0]=0; cn[0]=0; fa[0]=0; nm2[0]=0;
  if(starts(s,"(NH4)")){strcpy(sy,"NH4");cch=1;strcpy(cn,"ammonium");pos=5;c1=num(s,&pos);}
  else if(starts(s,"NH4")){strcpy(sy,"NH4");cch=1;strcpy(cn,"ammonium");pos=3;c1=num(s,&pos);}
  else{
    pos=0; z1=at(s,&pos); if(!z1)return bad();
    c1=num(s,&pos);
    if(ZCHG[z1]>0){strcpy(sy,ZSYM[z1]);cch=ZCHG[z1];lowername(z1,cn);}
  }
  if(pos>=n)return bad();
  if(sy[0]){
    int q=0;
    strcpy(rest,s+pos);
    if(rest[0]=='('){
      int m2,kk; char inner[16];
      for(k=0;rest[k];k++)if(rest[k]==')'&&!q)q=k;
      if(q<2)return bad();
      memcpy(inner,rest+1,q-1); inner[q-1]=0;
      kk=q+1; ca=num(rest,&kk); if(rest[kk])return bad();
      (void)m2;
      for(k=0;k<NP;k++)if(!strcmp(ZPF[k],inner)){strcpy(fa,ZPF[k]);strcpy(nm2,ZPN[k]);ach=ZPC[k];poly=1;}
    } else {
      int kk=0,b;
      for(k=0;k<NP;k++)if(!strcmp(ZPF[k],rest)){strcpy(fa,ZPF[k]);strcpy(nm2,ZPN[k]);ach=ZPC[k];poly=1;}
      if(!fa[0]){
        b=at(rest,&kk); if(!b)return bad();
        ca=num(rest,&kk); if(rest[kk])return bad();
        for(k=0;k<NA;k++)if(!strcmp(ZAS[k],ZSYM[b])){strcpy(fa,ZAS[k]);strcpy(nm2,ZAN[k]);ach=ZAC[k];}
      }
    }
    (void)poly;
    if(!fa[0])return bad();
    { int tot=ach*ca; if(tot%c1)return bad(); r=tot/c1; if(r<1||r>8)return bad(); }
    if(cch!=9&&cch!=r)return bad();
    strcpy(nm,cn);
    if(cch==9){cat(nm,"(");cat(nm,ZRU[r-1]);cat(nm,")");}
    cat(nm," "); cat(nm,nm2);
    strcpy(info,sy); cat(info," "); catn(info,r); cat(info,"+  "); cat(info,fa); cat(info," "); catn(info,ach); cat(info,"-");
    return mk(s,nm,"ionic",info);
  }
  { int b,c2,k2=-1,kk=pos; char px[16],an[24];
    b=at(s,&kk); if(!b||c1>10)return bad();
    c2=num(s,&kk); if(s[kk])return bad();
    for(k=0;k<NA;k++)if(!strcmp(ZAS[k],ZSYM[b]))k2=k;
    if(k2<0||c2>10)return bad();
    lowername(z1,nm); if(c1>1){ char t2[MAXS]; strcpy(t2,ZPX[c1-1]); cat(t2,nm); strcpy(nm,t2); }
    strcpy(an,ZAN[k2]); strcpy(px,ZPX[c2-1]);
    if(!strcmp(an,"oxide")){ int l=strlen(px); if(px[l-1]=='a'||px[l-1]=='o')px[l-1]=0; }
    cat(nm," "); cat(nm,px); cat(nm,an);
    return mk(s,nm,"covalent","nonmetal + nonmetal");
  }
}
static R f2c(const char*s){
  int n=strlen(s),k;
  if(!n)return bad();
  for(k=0;k<NS;k++)if(!strcmp(s,ZSF[k]))return mk(s,ZSN[k],"covalent","common name");
  if(s[0]=='H'&&n>1&&!islo(s[1])){
    int p=1,h=num(s,&p); const char*r=s+p; char nm[MAXS];
    if(!strcmp(r,"CN")&&h==1)return mk(s,"hydrocyanic acid","acid","binary acid");
    if(*r){
      for(k=0;k<NA;k++)if(ZAB[k]&&!strcmp(ZAS[k],r)&&ZAC[k]==h){
        int bl=strlen(ZAN[k])-3;
        strcpy(nm,"hydro"); strncat(nm,ZAN[k],bl);
        if(bl==4&&!strncmp(ZAN[k],"sulf",4))cat(nm,"ur");
        if(bl==6&&!strncmp(ZAN[k],"phosph",6))cat(nm,"or");
        cat(nm,"ic acid"); return mk(s,nm,"acid","binary acid");
      }
      for(k=0;k<NP;k++)if(!strcmp(ZPF[k],r)&&ZPC[k]==h){
        int pl=strlen(ZPN[k]);
        nm[0]=0; strncat(nm,ZPN[k],pl-3);
        if(pl-3==4&&!strncmp(ZPN[k],"sulf",4))cat(nm,"ur");
        if(pl-3==6&&!strncmp(ZPN[k],"phosph",6))cat(nm,"or");
        if(ends(ZPN[k],"ate")){cat(nm,"ic acid");return mk(s,nm,"acid","oxyacid");}
        if(ends(ZPN[k],"ite")){cat(nm,"ous acid");return mk(s,nm,"acid","oxyacid");}
      }
    }
  }
  return f2i(s);
}
static R f2n(const char*s){
  const char*dot=strchr(s,'.');
  if(dot){
    char base[MAXS]; int p=0,m,bl=dot-s; R r; char nm[MAXS];
    memcpy(base,s,bl); base[bl]=0;
    m=num(dot+1,&p);
    if(strcmp(dot+1+p,"H2O")||m<1||m>10)return bad();
    r=f2c(base); if(!r.ok)return bad();
    strcpy(nm,r.nm); cat(nm," "); cat(nm,ZPX[m-1]); cat(nm,"hydrate");
    return mk(s,nm,r.kind,r.info);
  }
  return f2c(s);
}

/* ---------- numbers typed by user ---------- */
static int isnum(const char*w){
  int dg=0; if(!*w)return 0;
  for(;*w;w++){ if(isdg(*w))dg++; else if(*w!='.')return 0; }
  return dg>0;
}
static int isp(const char*w){ /* 6e23 style */
  int k,n=strlen(w);
  for(k=1;k<n-1;k++) if(w[k]=='e'){
    char a[MAXS],b[MAXS]; memcpy(a,w,k); a[k]=0; strcpy(b,w+k+1);
    if(isnum(a)&&isnum(b))return 1;
  }
  return 0;
}
static float val(const char*w){
  float v=0,sc=1; int dot=0,e=0;
  for(;*w&&*w!='e';w++){ if(*w=='.')dot=1; else{ v=v*10+(*w-'0'); if(dot)sc*=10; } }
  v/=sc;
  if(*w=='e'){ w++; e=0; while(isdg(*w)){ if(e<1000)e=e*10+*w-'0'; w++; } while(e-->0)v*=10; }
  return v;
}

static void info(float ms,float gm,float pcnt){
  ps("molar mass "); pfix(ms,3); ps(" g/mol"); nl();
  if(gm>0){ float mo=gm/ms; psig(gm); ps(" g = "); psig(mo); ps(" mol"); nl(); psig(mo*AVO); ps(" particles"); nl(); }
  if(pcnt>0){ float mo=pcnt/AVO; psig(pcnt); ps(" particles = "); psig(mo); ps(" mol"); nl(); ps("= "); psig(mo*ms); ps(" g"); nl(); }
}

static int el_of(const char*s){
  char t[MAXS]; int k=0,z; norm(s,t); (void)k;
  z=z_name_ci(t); if(z)return z;
  { char u[4]; int m=0; u[0]=islo(s[0])?s[0]-32:s[0]; u[1]=s[1]; u[2]=0; if(s[1]&&s[2])return 0; z=at(u,&m); if(z&&!u[m])return z; }
  return 0;
}
/* element if: atomic number, element name, or symbol typed as "Fe"/"fe"/"C" (not "CO") */
static int el_strict(const char*in){
  char t[MAXS]; int k,v=0,z,L;
  norm(in,t);
  if(!t[0]||strchr(t,' '))return 0;
  if(isdg(t[0])){ for(k=0;isdg(t[k]);k++){ if(v<1000)v=v*10+t[k]-'0'; } return (!t[k]&&v>=1&&v<=118)?v:0; }
  z=z_name_ci(t); if(z)return z;
  L=strlen(in); while(L>0&&in[L-1]==' ')L--;
  { const char*a=in; while(*a==' ')a++; L=strlen(a); while(L>0&&a[L-1]==' ')L--;
    if(L==1||(L==2&&!isup(a[1]))){ char u[3]; int m=0; u[0]=islo(a[0])?a[0]-32:a[0]; u[1]=L==2?a[1]:0; u[2]=0; z=at(u,&m); if(z&&!u[m])return z; } }
  return 0;
}
static void elp(int z){
  int c=ZCHG[z],k;
  ps(ZSYM[z]); ps("  =  "); pc(ZNAM[z][0]-32); ps(ZNAM[z]+1); nl();
  ps("Z="); pint(z); ps("  ion charge: ");
  if(z==1)ps("1+ (1- as hydride)");
  else if(c==9)ps("varies: needs a roman numeral");
  else if(c>0){pint(c);ps("+");}
  else{
    int f=0;
    for(k=0;k<NA;k++)if(!strcmp(ZAS[k],ZSYM[z])){pint(ZAC[k]);ps("-");f=1;}
    if(!f)ps("none (no common ion)");
  }
  nl(); ps("molar mass "); pfix(ZMAS[z],3); ps(" g/mol"); nl();
}


/* ---------- composition / detail (nomenclature tool) ---------- */
static short tot[119], ecs[5][119]; static unsigned char eord[48]; static int neo; static char seen[119];
static int ecount_seg(const char*t,int mult){
  int d=0,k=0,z;
  memset(ecs[0],0,sizeof ecs[0]);
  while(t[k]){
    if(t[k]=='('){ if(++d>4)return 0; memset(ecs[d],0,sizeof ecs[d]); k++; }
    else if(t[k]==')'){
      int m,i; if(!d)return 0; k++; m=num(t,&k);
      for(i=1;i<=118;i++)ecs[d-1][i]+=ecs[d][i]*m;
      d--;
    } else {
      int m; z=at(t,&k); if(!z)return 0; m=num(t,&k);
      ecs[d][z]+=m;
      if(!seen[z]&&neo<47){seen[z]=1;eord[neo++]=z;}
    }
  }
  if(d)return 0;
  for(z=1;z<=118;z++)tot[z]+=ecs[0][z]*mult;
  return 1;
}
static int ecount(const char*f){
  char cur[MAXS]; int n=0,first=1,k,st,mu;
  memset(tot,0,sizeof tot); memset(seen,0,sizeof seen); neo=0;
  for(k=0;;k++){
    char c=f[k];
    if(c=='.'||c==0){
      cur[n]=0; st=0; mu=1; if(!first)mu=num(cur,&st);
      if(!ecount_seg(cur+st,mu))return 0;
      n=0; first=0; if(!c)break;
    } else if(n<MAXS-1)cur[n++]=c;
  }
  return 1;
}
static int lc;
static void it(const char*s){ int n=strlen(s); if(lc&&lc+1+n>36){nl();lc=0;} if(lc){pc(' ');lc++;} ps(s); lc+=n; }
static void itend(void){ if(lc){nl();lc=0;} }
static void fmtf(char*dst,int cap,float v,int d){
  char*sb=ob; int sc=ocap,sl=olen;
  ob=dst; ocap=cap; olen=0; dst[0]=0; pfix(v,d);
  ob=sb; ocap=sc; olen=sl;
}
static void detail(const R*r,float ms){
  int i,g=0,z; char b[24],f[MAXS]; float lo=9,hi=0;
  if(!ecount(r->f))return;
  for(i=0;i<neo;i++){ int c=tot[eord[i]]; g=g?gcd(g,c):c; }
  /* atoms */
  { int sum=0; for(i=0;i<neo;i++)sum+=tot[eord[i]];
    ps("atoms ("); pint(sum); ps("):"); lc=8; if(sum>99)lc=9;
    for(i=0;i<neo;i++){ z=eord[i]; strcpy(b,ZSYM[z]); if(tot[z]>1)catn(b,tot[z]); it(b); }
    itend(); }
  /* empirical / molecular */
  f[0]=0;
  for(i=0;i<neo;i++){ z=eord[i]; cat(f,ZSYM[z]); if(tot[z]/g>1)catn(f,tot[z]/g); }
  if(!strcmp(r->kind,"covalent")||!strcmp(r->kind,"acid")){
    ps("empirical "); ps(f); ps("  molecular "); ps(r->f); nl();
  } else if(strchr(r->f,'.')){ ps("formula unit "); ps(r->f); nl(); }
  else { ps("formula unit "); ps(r->f); ps("  empirical "); ps(f); nl(); }
  /* mass percent */
  ps("mass %:"); lc=7;
  for(i=0;i<neo;i++){ char t[16]; z=eord[i]; strcpy(b,ZSYM[z]); cat(b," "); fmtf(t,16,100.0f*ZMAS[z]*tot[z]/ms,2); cat(b,t); it(b); }
  itend();
  /* electronegativity */
  ps("EN (Pauling):"); lc=14;
  for(i=0;i<neo;i++){ char t[16]; z=eord[i]; strcpy(b,ZSYM[z]); cat(b," ");
    if(ZEN[z]){ float e=ZEN[z]/100.0f; fmtf(t,16,e,2); cat(b,t); if(e<lo)lo=e; if(e>hi)hi=e; } else cat(b,"?");
    it(b); }
  itend();
  if(hi>0&&hi>lo){
    float d=hi-lo; char t[16]; fmtf(t,16,d,2);
    ps("max dEN "); ps(t); ps(" -> ");
    if(!strcmp(r->kind,"ionic"))ps("ionic bond");
    else if(d<0.4f)ps("nonpolar covalent");
    else if(d<1.7f)ps("polar covalent");
    else ps("ionic character");
    nl();
  } else if(hi>0){ ps("dEN 0 -> nonpolar covalent"); nl(); }
}
static const char*ecat(int z){
  int g=ZGRP[z],b=ZBLK[z];
  if(z==1)return "nonmetal";
  if(g==1)return "alkali metal";
  if(g==2)return "alkaline earth metal";
  if(g==17)return "halogen";
  if(g==18)return "noble gas";
  if((z>=57&&z<=71))return "lanthanide";
  if((z>=89&&z<=103))return "actinide";
  if(b=='d')return "transition metal";
  switch(z){ case 5:case 14:case 32:case 33:case 51:case 52: return "metalloid";
    case 6:case 7:case 8:case 15:case 16:case 34: return "nonmetal"; }
  return "post-transition metal";
}
static void elem_full(int z){
  int c=ZCHG[z],k,g=ZGRP[z],v=0;
  ps(ZSYM[z]); ps("  =  "); pc(ZNAM[z][0]-32); ps(ZNAM[z]+1); ps("   Z="); pint(z); nl();
  ps("molar mass "); pfix(ZMAS[z],3); ps(" g/mol"); nl();
  ps(ecat(z)); nl();
  ps("period "); pint(ZPER[z]);
  if(g){ ps("  group "); pint(g); ps("  block "); pc(ZBLK[z]); } else ps("  f-block");
  nl();
  ps("config "); ps(ZCFG[z]); nl();
  if(g==1||g==2)v=g; else if(g>=13&&g<=18)v=g-10;
  if(z==2)v=2;
  if(v){ ps("valence e- "); pint(v); nl(); }
  ps("EN (Pauling) "); if(ZEN[z])pfix(ZEN[z]/100.0f,2); else ps("n/a"); nl();
  ps("ion: ");
  if(z==1)ps("1+ (1- as hydride)");
  else if(c==9)ps("varies, roman numeral");
  else if(c>0){pint(c);ps("+");}
  else{
    int f=0;
    for(k=0;k<NA;k++)if(!strcmp(ZAS[k],ZSYM[z])){pint(ZAC[k]);ps("-");f=1;}
    if(!f)ps("none common");
  }
  nl();
}

/* ---- case repair: let the user type "nacl" / "co2" / "mg3(po4)2" in lowercase ---- */
static char rc_in[MAXS], rc_out[MAXS]; static int rc_cnt; static R rc_res; static int rc_found;
static void rc_leaf(int o) __attribute__((noinline));
static int rc_mass; static char rc_fb[MAXS];
static void rc_leaf(int o){ rc_out[o]=0; rc_cnt++;
  if(rc_mass){ if(fmass(rc_out)>0){ strcpy(rc_fb,rc_out); rc_found=1; } return; }
  rc_res=f2n(rc_out); if(rc_res.ok==1)rc_found=1; }
static void rc_go(int i,int o){
  char c; int z;
  if(rc_found||rc_cnt>48)return;
  c=rc_in[i];
  if(!c){ rc_leaf(o); return; }
  if(!islo(c)){ rc_out[o]=c; rc_go(i+1,o+1); return; }
  rc_out[o]=c-32;
  z=z_sym(rc_out+o,1);
  if(z){ rc_go(i+1,o+1); if(rc_found)return; }
  if(islo(rc_in[i+1])){ rc_out[o+1]=rc_in[i+1]; z=z_sym(rc_out+o,2); if(z)rc_go(i+2,o+2); }
}
static R recase(const char*s){
  int i,hasup=0; rc_mass=0;
  for(i=0;s[i]&&i<MAXS-2;i++){ rc_in[i]=isup(s[i])?s[i]+32:s[i]; hasup|=isup(s[i]); }
  rc_in[i]=0; rc_cnt=0; rc_found=0; rc_res=bad();
  if(i>24)return rc_res;
  rc_go(0,0);
  return rc_res;
}

static int ismetal(int z){ const char*c=ecat(z); return strcmp(c,"nonmetal")&&strcmp(c,"metalloid")&&strcmp(c,"halogen")&&strcmp(c,"noble gas"); }
static int recase_mass(const char*s){
  int i; rc_mass=1;
  for(i=0;s[i]&&i<MAXS-2;i++)rc_in[i]=isup(s[i])?s[i]+32:s[i];
  rc_in[i]=0; rc_cnt=0; rc_found=0; rc_fb[0]=0;
  if(i<=24)rc_go(0,0);
  rc_mass=0; return rc_found;
}
static int run(const char*in,char*out,int outsz,int mode){
  char s[MAXS],lw[MAXS]; int n,k,l=0,isf; float gm=0,pcnt=0; R r;
  ob=out; ocap=outsz; olen=0; out[0]=0;
  /* collapse spaces */
  { int sp=1; for(;*in&&l<MAXS-1;in++){ if(*in==' '){sp=1;continue;} if(sp&&l)s[l++]=' '; sp=0; s[l++]=*in; } s[l]=0; }
  l=strlen(s);
  if(l>4&&!strcmp(s+l-4,"(aq)")){ s[l-4]=0; while(l>0&&s[l-1]==' ')s[--l]=0; l=strlen(s); }
  n=nwords(s);
  if(n>1){
    int ok=0; word(s,n-1,lw);
    if(isp(lw)){pcnt=val(lw);ok=1;}
    else if(isnum(lw)){gm=val(lw);ok=1;}
    if(ok&&(gm>1e12f||pcnt>1e37f)){ ps("number too large"); return 0; }
    if(ok){ s[strlen(s)-strlen(lw)]=0; l=strlen(s); while(l>0&&s[l-1]==' ')s[--l]=0; n--; }
  }
  if(!s[0]){ ps("type a name or formula"); return 0; }
  if(mode==0&&n==1){ int z=el_strict(s); if(z){ ps("> element"); nl(); elem_full(z); return 1; } }
  isf=0; r=bad();
  if(n==1&&(isup(s[0])||s[0]=='(')){ isf=1; r=f2n(s); if(!r.ok){isf=0; r=n2f(s);} }
  else r=n2f(s);
  if(r.ok==2){ ps("this metal needs a roman numeral,"); nl(); ps("e.g. iron(III) oxide"); return 0; }
  if(!r.ok){
    int z=0; float ms=-1;
    if(n==1)z=el_of(s);
    if(z){ elp(z); return 1; }
    if(n==1){ R q=recase(s); if(q.ok==1){ r=q; isf=1; goto show; } }
    if(n==1){ ms=fmass(s); if(ms<=0&&recase_mass(s)){ strcpy(s,rc_fb); ms=fmass(s); } }
    if(ms>0){ if(mode==0){ R q=mk(s,"","covalent","");
        if(ecount(s)){ int i; for(i=0;i<neo;i++)if(ismetal(eord[i]))strcpy(q.kind,"ionic"); }
        ps("> formula"); nl();
        if(strcmp(q.kind,"ionic")){ ps(s); ps("  (molecular, no naming rule)"); }
        else { ps("no name found (charges do not balance)"); }
        nl(); detail(&q,ms); } else { ps("no name found (charges do not balance)"); nl(); info(ms,gm,pcnt); } return 1; }
    ps("not recognized: "); ps(s); nl(); ps("formulas need exact case: Mg3(PO4)2"); nl(); ps("names: iron(III) oxide, sulfuric acid");
    return 0;
  }
show:
  if(mode==0){ ps(isf?"> formula -> name":"> name -> formula"); nl(); }
  ps(r.f); ps("  =  "); ps(r.nm); nl();
  ps(r.kind); ps(": "); ps(r.info); nl();
  if(mode==0){ detail(&r,fmass(r.f)); } else info(fmass(r.f),gm,pcnt);
  (void)k; (void)isf;
  return 1;
}

int chem_run(const char*in,char*out,int outsz){ return run(in,out,outsz,1); }
int chem_nomen(const char*in,char*out,int outsz){ return run(in,out,outsz,0); }
int chem_element(const char*in,char*out,int outsz){
  char s[MAXS],t[MAXS]; int z=0,v=0,k=0;
  ob=out; ocap=outsz; olen=0; out[0]=0; lc=0;
  norm(in,t);
  if(!t[0]){ ps("type a symbol, name or Z"); return 0; }
  if(isdg(t[0])){ for(;isdg(t[k]);k++)v=v*10+t[k]-'0'; if(!t[k]&&v>=1&&v<=118)z=v; }
  else z=el_of(in);
  (void)s;
  if(!z){ ps("no such element: "); ps(t); nl(); ps("try fe, iron, or 26"); return 0; }
  elem_full(z); return 1;
}
