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

# analytic distortion: gain(w) = | sum_k H(e^{j(w-2pi k/D)})^2 |  (synthesis=analysis=h, x D)
def analytic_g(h, frs):
    Hn=h/h.sum()
    w,H=freqz(Hn, worN=8192, whole=True)  # 0..2pi
    H2=H**2
    Mg=len(w)
    out=[]
    for fr in frs:
        s=0j
        for k in range(D):
            idx=int(round(((fr-2*PI*k/D)%(2*PI))/(2*PI)*Mg))%Mg
            s+=H2[idx]
        out.append(20*np.log10(abs(s)))
    return np.array(out)

h=root_nyquist(129,0.30,16.0)
frs=[0.3,0.5,1.2,2.0, PI/8, 2*PI/8, 3*PI/8, 4*PI/8, 5*PI/8, 6*PI/8, 7*PI/8]
sg=[sim_g(h,f) for f in frs]
ag=analytic_g(h,frs)
print("fr        sim       analytic")
for f,s,a in zip(frs,sg,ag):
    print(f"{f:.4f}  {s:+.4f}  {a:+.4f}")
