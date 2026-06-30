import numpy as np
from scipy.signal import freqz
D=8; PI=np.pi
def root_nyquist(N, rolloff, beta):
    M=16384; w=np.linspace(0,PI,M); wc,bw=PI/D, rolloff*PI/D
    P=np.zeros(M); P[w<=wc-bw]=1.0
    tr=(w>=wc-bw)&(w<=wc+bw); P[tr]=0.5*(1+np.cos(PI*(w[tr]-(wc-bw))/(2*bw)))
    mag=np.sqrt(P); full=np.concatenate([mag,mag[-2:0:-1]])
    h=np.fft.fftshift(np.fft.ifft(full).real); c=len(h)//2
    h=h[c-N//2:c+N//2+1]*np.kaiser(N,beta); return h/h.sum()

def sim_g(h,fr):
    N=len(h); n=np.arange(N); hk=np.array([h*np.exp(1j*2*PI*k*n/D) for k in range(D)])
    L=16384;x=np.cos(fr*np.arange(L));y=np.zeros(L,dtype=complex)
    for k in range(D):
        sub=np.convolve(x,hk[k])[:L];sd=np.zeros_like(sub);sd[::D]=sub[::D];y+=np.convolve(sd,hk[k])[:L]
    y=np.real(y)*D;seg=slice(L//2,L//2+4096)
    return 20*np.log10(np.sqrt(np.mean(y[seg]**2))/np.sqrt(np.mean(x[seg]**2)))

def Hdtft(hn, wvals):
    n=np.arange(len(hn))
    return np.array([np.sum(hn*np.exp(-1j*w*n)) for w in np.atleast_1d(wvals)])

def analytic_g(h, fr, base=200000):
    # output components from cos(fr n): a_l(theta)=sum_k H(theta-2pi k/D) H(theta-2pi(k-l)/D)
    hn=h/h.sum()
    n=np.arange(base, base+4096)  # match steady-state window region
    def out_for(theta):
        ks=np.arange(D)
        Hk=Hdtft(hn, theta-2*PI*ks/D)  # H(theta-2pi k/D)
        comps=[]  # (freq, complex amp)
        for l in range(D):
            # a_l = sum_k Hk[k]*H(theta-2pi(k-l)/D)
            Hkl=Hdtft(hn, theta-2*PI*((ks-l))/D)
            a_l=np.sum(Hk*Hkl)
            comps.append((theta+2*PI*l/D, a_l))
        return comps
    y=np.zeros(len(n),dtype=complex)
    for (f,a) in out_for(fr):
        y+=0.5*a*np.exp(1j*f*n)
    for (f,a) in out_for(-fr):
        y+=0.5*a*np.exp(1j*f*n)
    y=np.real(y)
    rms=np.sqrt(np.mean(y**2))
    return 20*np.log10(rms/np.sqrt(0.5))

h=root_nyquist(129,0.30,16.0)
frs=[0.3,0.5,1.2,2.0, PI/8,2*PI/8,3*PI/8,4*PI/8,5*PI/8,6*PI/8,7*PI/8]
print("fr        sim       analytic")
for f in frs:
    print(f"{f:.4f}  {sim_g(h,f):+.4f}  {analytic_g(h,f):+.4f}")
