/*------------------------------------------------------------------------------
* rtklib unit test driver : ppp ionosphere model
*-----------------------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

/* include the implementation to exercise the private iono helpers */
#include "../../src/ppp.c"

static void init_rtk(rtk_t *rtk, const prcopt_t *opt)
{
    memset(rtk,0,sizeof(*rtk));
    rtk->opt=*opt;
    rtk->nx=pppnx(&rtk->opt);
    rtk->x=calloc((size_t)rtk->nx,sizeof(double));
    rtk->P=calloc((size_t)rtk->nx*rtk->nx,sizeof(double));
    assert(rtk->x&&rtk->P);
}
static void free_rtk(rtk_t *rtk)
{
    free(rtk->x);
    free(rtk->P);
}
/* estimated iono delay is vertical: model_iono() must return the slant delay */
static void utest_est_model(void)
{
    prcopt_t opt=prcopt_default;
    rtk_t rtk;
    nav_t nav={0};
    gtime_t time=epoch2time((double[]){2020,1,1,0,0,0});
    double pos[3]={0.0,0.0,0.0},azel[2]={0.0,30.0*D2R};
    double dion=0.0,var=0.0,map;
    int sat=satno(SYS_GPS,1),j;

    opt.nf=1;
    opt.ionoopt=IONOOPT_EST;
    init_rtk(&rtk,&opt);

    j=II(sat,&rtk.opt);
    rtk.x[j]=5.0; /* vertical delay */

    assert(model_iono(time,pos,azel,&rtk.opt,sat,rtk.x,&nav,&dion,&var));
    map=ionmapf(pos,azel);
    printf("est model: dion=%.6f expected=%.6f map=%.6f\n",
           dion,rtk.x[j]*map,map);
    assert(fabs(dion-rtk.x[j]*map)<1E-9);

    free_rtk(&rtk);
    printf("%s utest_est_model : OK\n",__FILE__);
}
/* broadcast iono delay is already slant: ppp_res() must not map it again */
static void utest_brdc_residual(void)
{
    prcopt_t opt=prcopt_default;
    rtk_t rtk;
    nav_t nav={0};
    obsd_t obs={0};
    gtime_t time=epoch2time((double[]){2020,1,1,0,0,0});
    double rr[3]={6378137.0,0.0,0.0};
    double rs[6],e[3],pos[3],azel[2],dion,dtrp,rng;
    double dts[2]={0.0},var_rs[1]={0.0},dr[3]={0.0};
    double v[2]={0.0},R[4]={0.0},azel_out[2],*H;
    int svh[1]={0},exc[1]={0},sat=satno(SYS_GPS,1),i,nv;

    opt.nf=1;
    opt.ionoopt=IONOOPT_BRDC;
    opt.tropopt=TROPOPT_SAAS;
    opt.navsys=SYS_GPS;
    opt.maxinno[0]=opt.maxinno[1]=0.0; /* keep the phase residual from rejecting */
    init_rtk(&rtk,&opt);
    H=calloc((size_t)rtk.nx*2,sizeof(double));
    assert(H);
    for (i=0;i<3;i++) rtk.x[i]=rr[i];
    rtk.sol.time=time;

    memset(rs,0,sizeof(rs));
    rs[0]=rr[0]+20200000.0*cos(30.0*D2R);
    rs[2]=rr[2]+20200000.0*sin(30.0*D2R);

    ecef2pos(rr,pos);
    rng=geodist(rs,rr,e);
    satazel(pos,e,azel);
    dion=ionmodel(time,nav.ion_gps,pos,azel);
    dtrp=tropmodel(time,pos,azel,REL_HUMI);

    obs.time=time;
    obs.sat=sat;
    obs.code[0]=CODE_L1C;
    obs.L[0]=100.0;
    obs.P[0]=rng+dtrp+dion; /* exact code measurement for this model */
    obs.SNR[0]=45.0;
    rtk.ssat[sat-1].vs=1;

    nv=ppp_res(0,&obs,1,rs,dts,var_rs,svh,dr,exc,&nav,rtk.x,&rtk,v,H,R,
               azel_out);
    printf("brdc model: rng=%.3f dion=%.6f res=%.6f\n",rng,dion,v[0]);
    assert(nv==1);
    assert(fabs(v[0])<1E-4);

    free(H);
    free_rtk(&rtk);
    printf("%s utest_brdc_residual : OK\n",__FILE__);
}
/* udiono_ppp() initializes the L1-referenced vertical delay, not the
 * delay at the first signal frequency */
static void utest_udiono_l1_reference(void)
{
    prcopt_t opt=prcopt_default;
    rtk_t rtk;
    nav_t nav={0};
    obsd_t obs={0};
    gtime_t time=epoch2time((double[]){2020,1,1,0,0,0});
    double rr[3]={6378137.0,0.0,0.0},pos[3],azel[2]={0.0,30.0*D2R};
    double p0=1000.0,p1=1010.0,f0,f1,map,expected;
    int sat=satno(SYS_CMP,1),j;

    opt.nf=2;
    opt.ionoopt=IONOOPT_EST;
    opt.navsys=SYS_CMP;
    init_rtk(&rtk,&opt);

    rtk.sol.time=time;
    for (j=0;j<3;j++) rtk.sol.rr[j]=rr[j];
    rtk.ssat[sat-1].azel[0]=azel[0];
    rtk.ssat[sat-1].azel[1]=azel[1];
    rtk.ssat[sat-1].outc[0]=0;

    obs.time=time;
    obs.sat=sat;
    obs.code[0]=CODE_L2I; /* B1I: not the L1 reference frequency */
    obs.code[1]=CODE_L7I; /* B2bI */
    obs.L[0]=100.0;
    obs.L[1]=100.0;
    obs.P[0]=p0;
    obs.P[1]=p1;
    obs.SNR[0]=45.0;
    obs.SNR[1]=45.0;

    ecef2pos(rr,pos);
    f0=sat2freq(sat,CODE_L2I,&nav);
    f1=sat2freq(sat,CODE_L7I,&nav);
    map=ionmapf(pos,azel);

    udiono_ppp(&rtk,&obs,1,&nav);

    expected=(p0-p1)/(SQR(FREQL1/f0)-SQR(FREQL1/f1))/map;
    j=II(sat,&rtk.opt);
    printf("udiono: f0=%.1f f1=%.1f map=%.6f x=%.6f expected=%.6f\n",
           f0,f1,map,rtk.x[j],expected);
    assert(fabs(rtk.x[j]-expected)<1E-5);

    free_rtk(&rtk);
    printf("%s utest_udiono_l1_reference : OK\n",__FILE__);
}
/* udbias_ppp() uses the estimated iono state for the reference frequency's
 * phase bias, so the L1-referenced state must be converted to that signal */
static void utest_udbias_reference(void)
{
    prcopt_t opt=prcopt_default;
    rtk_t rtk;
    nav_t nav={0};
    obsd_t obs={0};
    gtime_t time=epoch2time((double[]){2020,1,1,0,0,0});
    double rr[3]={6378137.0,0.0,0.0},rs[6]={0.0},e[3],pos[3],azel[2];
    double dr[3]={0.0},f0,f1,map,ion_f0,lam0,p0=20200000.0,n=100.0;
    int sat=satno(SYS_CMP,1),j;

    opt.nf=2;
    opt.ionoopt=IONOOPT_EST;
    opt.navsys=SYS_CMP;
    init_rtk(&rtk,&opt);

    for (j=0;j<3;j++) rtk.x[j]=rr[j];
    rtk.sol.time=time;
    rtk.tt=1.0;
    rtk.ssat[sat-1].azel[0]=0.0;
    rtk.ssat[sat-1].azel[1]=30.0*D2R;

    rs[0]=rr[0]+20200000.0*cos(30.0*D2R);
    rs[2]=rr[2]+20200000.0*sin(30.0*D2R);
    ecef2pos(rr,pos);
    geodist(rs,rr,e);
    satazel(pos,e,azel);

    f0=sat2freq(sat,CODE_L2I,&nav);
    f1=sat2freq(sat,CODE_L7I,&nav);
    map=ionmapf(pos,azel);
    lam0=CLIGHT/f0;
    ion_f0=10.0*map*SQR(FREQL1/f0); /* vertical state 10 m -> B1I slant */
    rtk.x[II(sat,&rtk.opt)]=10.0;

    obs.time=time;
    obs.sat=sat;
    obs.code[0]=CODE_L2I;
    obs.code[1]=CODE_L7I;
    obs.P[0]=p0;
    obs.P[1]=p0;
    /* make the phase-code bias exactly n cycles at B1I */
    obs.L[0]=(p0-2.0*ion_f0+n*lam0)*f0/CLIGHT;
    obs.L[1]=(p0-2.0*ion_f0+n*lam0)*f1/CLIGHT;
    obs.SNR[0]=45.0;
    obs.SNR[1]=45.0;

    udbias_ppp(&rtk,&obs,1,&nav,rs,dr);

    j=IB(sat,0,&rtk.opt);
    printf("udbias: f0=%.1f map=%.6f x=%.6f expected=%.6f\n",
           f0,map,rtk.x[j],n);
    assert(fabs(rtk.x[j]-n)<1E-3);

    free_rtk(&rtk);
    printf("%s utest_udbias_reference : OK\n",__FILE__);
}
/* receiver code-DCB layout: first two signals are absorbed when the iono is
 * estimated; all but the first signal are estimated when the iono is modeled */
static void utest_dcb_layout(void)
{
    prcopt_t est=prcopt_default,mod=prcopt_default,off=prcopt_default;
    prcopt_t iflc=prcopt_default;
    rtk_t rtk;
    int nc,base,pppnx_est2,pppnx_mod2;

    est.ionoopt=IONOOPT_EST;
    mod.ionoopt=IONOOPT_BRDC;
    off.ionoopt=IONOOPT_OFF;
    iflc.ionoopt=IONOOPT_IFLC;
    nc=NC(&est);

    /* nf=2: estimated iono has no receiver DCB; modeled/off has one per system */
    est.nf=2;
    mod.nf=2;
    off.nf=2;
    assert(ND(&est)==0);
    assert(ND(&mod)==nc);
    assert(ND(&off)==nc);
    assert(ID(0,1,&off)==NP(&off)+NC(&off)+NCD(&off)+NT(&off)+NI(&off));
    pppnx_est2=pppnx(&est);
    pppnx_mod2=pppnx(&mod);

    /* nf=3: estimated iono estimates only the third signal; modeled/off
     * estimates the second and third signals */
    est.nf=3;
    mod.nf=3;
    off.nf=3;
    assert(ND(&est)==nc);
    assert(ND(&mod)==2*nc);
    assert(ND(&off)==2*nc);
    assert(pppnx(&est)-pppnx_est2==MAXSAT+nc);
    assert(pppnx(&mod)-pppnx_mod2==MAXSAT+nc);

    /* the estimated-iono block starts at f=2, the modeled block at f=1 */
    base=NP(&est)+NC(&est)+NCD(&est)+NT(&est)+NI(&est);
    assert(ID(0,2,&est)==base);
    assert(ID(0,1,&mod)==NP(&mod)+NC(&mod)+NCD(&mod)+NT(&mod)+NI(&mod));

    /* the last DCB state is immediately before the ambiguity block */
    assert(ID(nc-1,NF(&est)-1,&est)==NR(&est)-1);
    assert(IB(1,0,&est)==NR(&est));

    /* code_dcb only reads the estimated slots */
    init_rtk(&rtk,&est);
    rtk.x[ID(0,2,&rtk.opt)]=1.25;
    assert(code_dcb(rtk.x,0,2,&rtk.opt)==1.25);
    assert(code_dcb(rtk.x,0,1,&rtk.opt)==0.0);
    assert(code_dcb(rtk.x,0,0,&rtk.opt)==0.0);
    free_rtk(&rtk);

    init_rtk(&rtk,&mod);
    rtk.x[ID(0,1,&rtk.opt)]=-5.0;
    rtk.x[ID(0,2,&rtk.opt)]=-7.0;
    assert(code_dcb(rtk.x,0,1,&rtk.opt)==-5.0);
    assert(code_dcb(rtk.x,0,2,&rtk.opt)==-7.0);
    assert(code_dcb(rtk.x,0,0,&rtk.opt)==0.0);
    free_rtk(&rtk);

    /* no DCB states for single-frequency or iono-free processing */
    est.nf=1;
    mod.nf=1;
    iflc.nf=3;
    assert(ND(&est)==0);
    assert(ND(&mod)==0);
    assert(ND(&iflc)==0);

    printf("%s utest_dcb_layout : OK\n",__FILE__);
}
int main(int argc, char **argv)
{
    if (argc>1) {
        if (!strcmp(argv[1],"est")) utest_est_model();
        else if (!strcmp(argv[1],"brdc")) utest_brdc_residual();
        else if (!strcmp(argv[1],"udiono")) utest_udiono_l1_reference();
        else if (!strcmp(argv[1],"udbias")) utest_udbias_reference();
        else if (!strcmp(argv[1],"dcb")) utest_dcb_layout();
        else return 1;
        return 0;
    }
    utest_est_model();
    utest_brdc_residual();
    utest_udiono_l1_reference();
    utest_udbias_reference();
    utest_dcb_layout();
    return 0;
}
