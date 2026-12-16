/*------------------------------------------------------------------------------
* rtklib unit test driver : Galileo frequency slots and antenna mapping
*-----------------------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#include "../../src/rtklib.h"

/* include the implementation to exercise the private prange() */
#include "../../src/pntpos.c"

/* Galileo slot order: E1=0, E5a=1, E5b=2, E6=3, E5ab=4 */
static void utest1(void)
{
    static const struct { uint8_t code; int idx; double freq; } tbl[]={
        {CODE_L1C,0,FREQL1  }, /* E1   */
        {CODE_L5Q,1,FREQL5  }, /* E5a  */
        {CODE_L7Q,2,FREQE5b }, /* E5b  */
        {CODE_L6C,3,FREQL6  }, /* E6   */
        {CODE_L8Q,4,FREQE5ab}  /* E5ab */
    };
    int i;

    for (i=0;i<5;i++) {
        printf("GAL %s : idx=%d freq=%9.4f MHz\n",code2obs(tbl[i].code),
               code2idx(SYS_GAL,tbl[i].code),
               code2freq(SYS_GAL,tbl[i].code,0)*1E-6);
        assert(code2idx(SYS_GAL,tbl[i].code)==tbl[i].idx);
        assert(fabs(code2freq(SYS_GAL,tbl[i].code,0)-tbl[i].freq)<1.0);
    }
    printf("%s utest1 : OK\n",__FILE__);
}
/* ANTEX Galileo frequencies are saved to the matching slot (E05->1, E07->2) */
static void utest2(void)
{
    pcvs_t pcvs={0};
    pcv_t *pcv;
    double ep[]={2021,1,1,0,0,0};
    gtime_t time=epoch2time(ep);
    int sat=satid2no("E11");

    assert(sat>0);
    assert(readpcv("../../data/ant/igs14.atx",&pcvs));
    assert((pcv=searchpcv(sat,"",time,&pcvs))!=NULL);

    printf("E11 pcv up: %.2f %.2f %.2f\n",
           pcv->off[0][2],pcv->off[1][2],pcv->off[2][2]);

    /* E01 -> slot 0, E05 (E5a) -> slot 1, E07 (E5b) -> slot 2
       ANTEX NEU is in mm, decodef() scales to m */
    assert(fabs(pcv->off[0][2]-0.81177)<1E-6);
    assert(fabs(pcv->off[1][2]-0.79185)<1E-6);
    assert(fabs(pcv->off[2][2]-0.79795)<1E-6);

    free(pcvs.pcv);
    printf("%s utest2 : OK\n",__FILE__);
}
/* iono-free second frequency: Galileo always uses E5a (slot 1) */
static void utest3(void)
{
    printf("seliflc: GAL nf2=%d nf3=%d GPS nf3=%d GLO nf3=%d\n",
           seliflc(2,SYS_GAL),seliflc(3,SYS_GAL),
           seliflc(3,SYS_GPS),seliflc(3,SYS_GLO));

    assert(seliflc(2,SYS_GAL)==1);
    assert(seliflc(3,SYS_GAL)==1);
    assert(seliflc(3,SYS_GPS)==2);
    assert(seliflc(3,SYS_GLO)==1);
    printf("%s utest3 : OK\n",__FILE__);
}
/* Galileo iono-free pseudorange uses E1-E5a, not E1-E5b */
static void utest4(void)
{
    nav_t nav={0};
    prcopt_t opt=prcopt_default;
    obsd_t obs={0};
    double var=0.0,P,e5a,e5b,gamma5a,gamma5b;
    int sat=satno(SYS_GAL,11);

    obs.sat=sat;
    obs.code[0]=CODE_L1C; /* E1  */
    obs.code[1]=CODE_L5Q; /* E5a */
    obs.P[0]=2.2E7;
    obs.P[1]=2.2E7+100.0;
    opt.ionoopt=IONOOPT_IFLC;
    opt.nf=2;

    P=prange(&obs,&nav,&opt,&var);

    gamma5a=SQR(FREQL1/FREQL5);
    gamma5b=SQR(FREQL1/FREQE5b);
    e5a=(obs.P[1]-gamma5a*obs.P[0])/(1.0-gamma5a);
    e5b=(obs.P[1]-gamma5b*obs.P[0])/(1.0-gamma5b);

    printf("GAL prange: %.3f (E1-E5a %.3f, E1-E5b %.3f)\n",P,e5a,e5b);

    assert(fabs(P-e5a)<1E-6);
    assert(fabs(P-e5b)>0.01);
    printf("%s utest4 : OK\n",__FILE__);
}
/* .pos header frequency label follows the new slot order (E5a in slot 1) */
static void utest5(void)
{
    prcopt_t opt=prcopt_default;
    uint8_t buff[2048];
    const char *s;

    opt.mode=PMODE_KINEMA;

    opt.nf=2;
    outprcopts(buff,&opt);
    s=(const char *)buff;
    printf("pos header (nf=2): %.28s\n",strstr(s,"freqs     :"));
    assert(strstr(s,"freqs     : L1+L2/E5a\r\n")!=NULL);
    assert(strstr(s,"E5b")==NULL);

    opt.nf=3;
    outprcopts(buff,&opt);
    s=(const char *)buff;
    printf("pos header (nf=3): %.28s\n",strstr(s,"freqs     :"));
    assert(strstr(s,"freqs     : L1+L2/E5a+L5/E5b\r\n")!=NULL);

    printf("%s utest5 : OK\n",__FILE__);
}
int main(void)
{
    utest1();
    utest2();
    utest3();
    utest4();
    utest5();
    return 0;
}
