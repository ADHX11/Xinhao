/* test_subband.c — PC端验证 user_adda.c 的多相+DFT 算法正确性 (gcc编译)
 * 复制 user_adda.c 的核心算法(去掉硬件依赖), 与直接卷积参考对比.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "../Code/User/user_driver/20_adda/subband_coeff.h"

#define FRM_LEN 1024
#define DEC     (FRM_LEN / SUBBAND_D)
#define POLY    ((SUBBAND_ORDER + SUBBAND_D - 1) / SUBBAND_D)
#define PI 3.14159265358979323846f

static float poly_h[SUBBAND_D][POLY];
static float tw_cos[SUBBAND_D][SUBBAND_D], tw_sin[SUBBAND_D][SUBBAND_D];
static float ana_line[SUBBAND_ORDER - 1 + FRM_LEN];
static float sub_band[SUBBAND_D][DEC][2];
static float syn_w[SUBBAND_D][POLY - 1 + DEC][2];

static void init(void){
    long p,l,k,idx;
    for(p=0;p<SUBBAND_D;p++)for(l=0;l<POLY;l++){idx=l*SUBBAND_D+p;poly_h[p][l]=(idx<SUBBAND_ORDER)?SUBBAND_PROTO[idx]:0.0f;}
    for(k=0;k<SUBBAND_D;k++)for(p=0;p<SUBBAND_D;p++){float ph=2.0f*PI*k*p/SUBBAND_D;tw_cos[k][p]=cosf(ph);tw_sin[k][p]=sinf(ph);}
    memset(ana_line,0,sizeof(ana_line));memset(syn_w,0,sizeof(syn_w));
}
static void analysis(const short*a){
    long n,m,p,l,k;
    for(n=0;n<SUBBAND_ORDER-1;n++)ana_line[n]=ana_line[n+FRM_LEN];
    for(n=0;n<FRM_LEN;n++)ana_line[n+SUBBAND_ORDER-1]=(float)a[n];
    for(m=0;m<DEC;m++){
        float v[SUBBAND_D]; long base=(SUBBAND_ORDER-1)+m*SUBBAND_D;
        for(p=0;p<SUBBAND_D;p++){float acc=0;for(l=0;l<POLY;l++){long idx=l*SUBBAND_D+p;if(idx<SUBBAND_ORDER)acc+=poly_h[p][l]*ana_line[base-idx];}v[p]=acc;}
        for(k=0;k<SUBBAND_D;k++){float re=0,im=0;for(p=0;p<SUBBAND_D;p++){re+=v[p]*tw_cos[k][p];im+=v[p]*tw_sin[k][p];}sub_band[k][m][0]=re;sub_band[k][m][1]=im;}
    }
}
static void synthesis(float*out){  /* 输出 float 便于比较, 不量化 */
    long m,r,k,q,l;
    for(r=0;r<SUBBAND_D;r++)for(m=0;m<POLY-1;m++){syn_w[r][m][0]=syn_w[r][m+DEC][0];syn_w[r][m][1]=syn_w[r][m+DEC][1];}
    for(m=0;m<DEC;m++)for(r=0;r<SUBBAND_D;r++){
        float re=0,im=0;
        for(k=0;k<SUBBAND_D;k++){re+=sub_band[k][m][0]*tw_cos[k][r]-sub_band[k][m][1]*tw_sin[k][r];im+=sub_band[k][m][0]*tw_sin[k][r]+sub_band[k][m][1]*tw_cos[k][r];}
        syn_w[r][POLY-1+m][0]=re;syn_w[r][POLY-1+m][1]=im;
    }
    for(q=0;q<DEC;q++)for(r=0;r<SUBBAND_D;r++){float acc=0;for(l=0;l<POLY;l++){long idx=l*SUBBAND_D+r;if(idx<SUBBAND_ORDER)acc+=poly_h[r][l]*syn_w[r][POLY-1+q-l][0];}out[q*SUBBAND_D+r]=acc*(float)SUBBAND_D;}
}

/* 直接卷积参考(双精度), 整段处理 */
static void direct_ref(const double*x,int L,double*y){
    int t,k,n; double hk_re,hk_im;
    double *sub_re=calloc(L,sizeof(double)),*sub_im=calloc(L,sizeof(double));
    double *up_re=calloc(L,sizeof(double)),*up_im=calloc(L,sizeof(double));
    for(t=0;t<L;t++)y[t]=0;
    for(k=0;k<SUBBAND_D;k++){
        for(t=0;t<L;t++){double sr=0,si=0;for(n=0;n<SUBBAND_ORDER;n++){if(t-n<0)break;double ph=2*PI*k*n/SUBBAND_D;hk_re=SUBBAND_PROTO[n]*cos(ph);hk_im=SUBBAND_PROTO[n]*sin(ph);sr+=hk_re*x[t-n];si+=hk_im*x[t-n];}sub_re[t]=sr;sub_im[t]=si;}
        for(t=0;t<L;t++){up_re[t]=0;up_im[t]=0;}for(t=0;t<L;t+=SUBBAND_D){up_re[t]=sub_re[t];up_im[t]=sub_im[t];}
        for(t=0;t<L;t++){double sr=0;for(n=0;n<SUBBAND_ORDER;n++){if(t-n<0)break;double ph=2*PI*k*n/SUBBAND_D;double hr=SUBBAND_PROTO[n]*cos(ph),hi=SUBBAND_PROTO[n]*sin(ph);sr+=hr*up_re[t-n]-hi*up_im[t-n];}y[t]+=sr;}
    }
    for(t=0;t<L;t++)y[t]*=SUBBAND_D;
    free(sub_re);free(sub_im);free(up_re);free(up_im);
}

int main(void){
    init();
    int L=3*FRM_LEN, t, f;
    short *xin=malloc(L*sizeof(short));
    double *xd=malloc(L*sizeof(double)),*yref=malloc(L*sizeof(double));
    float *yc=malloc(L*sizeof(float));
    srand(1);
    for(t=0;t<L;t++){double v=(rand()/(double)RAND_MAX-0.5)*2000.0;xin[t]=(short)v;xd[t]=v;}
    /* C 多相: 逐帧 */
    for(f=0;f<3;f++)( analysis(xin+f*FRM_LEN), synthesis(yc+f*FRM_LEN) );
    /* 直接参考 */
    direct_ref(xd,L,yref);
    /* 比较中间帧(避开冷启动), 多相输出已×D, 直接参考也×D, 应一致 */
    double num=0,den=0,maxerr=0;
    for(t=FRM_LEN; t<2*FRM_LEN; t++){double e=fabs(yc[t]-yref[t]);if(e>maxerr)maxerr=e;num+=e*e;den+=yref[t]*yref[t];}
    printf("C多相 vs 直接卷积参考: 相对RMS误差=%.3e  最大绝对误差=%.3e\n",sqrt(num/den),maxerr);
    /* 重构精度: 输出应≈输入延迟64样点 */
    int gd=(SUBBAND_ORDER-1)/2; num=0;den=0;
    for(t=FRM_LEN;t<2*FRM_LEN;t++){double e=yc[t]-xd[t-gd];num+=e*e;den+=xd[t-gd]*xd[t-gd];}
    printf("重构 vs 输入延迟%d: 相对RMS误差=%.3e (越小越接近完美重构)\n",gd,sqrt(num/den));
    return 0;
}
