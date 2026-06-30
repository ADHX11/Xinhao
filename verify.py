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

def sine_gain_ripple(h):
    N=len(h); n=np.arange(N); hk=np.array([h*np.exp(1j*2*PI*k*n/D) for k in range(D)])
    def g(fr):
        L=16384;x=np.cos(fr*np.arange(L));y=np.zeros(L,dtype=complex)
        for k in range(D):
            sub=np.convolve(x,hk[k])[:L];sd=np.zeros_like(sub);sd[::D]=sub[::D];y+=np.convolve(sd,hk[k])[:L]
        y=np.real(y)*D;seg=slice(L//2,L//2+4096)
        return 20*np.log10(np.sqrt(np.mean(y[seg]**2))/np.sqrt(np.mean(x[seg]**2)))
    frs=list(np.linspace(0.02,PI-0.02,1500))+[k*PI/D for k in range(1,D)]+[k*PI/D+1e-3 for k in range(1,D)]+[k*PI/D-1e-3 for k in range(1,D)]
    gs=np.array([g(f) for f in frs])
    return gs.max()-gs.min(), gs.max(), gs.min()

def boundary_gains(h):
    N=len(h); n=np.arange(N); hk=np.array([h*np.exp(1j*2*PI*k*n/D) for k in range(D)])
    def g(fr):
        L=16384;x=np.cos(fr*np.arange(L));y=np.zeros(L,dtype=complex)
        for k in range(D):
            sub=np.convolve(x,hk[k])[:L];sd=np.zeros_like(sub);sd[::D]=sub[::D];y+=np.convolve(sd,hk[k])[:L]
        y=np.real(y)*D;seg=slice(L//2,L//2+4096)
        return 20*np.log10(np.sqrt(np.mean(y[seg]**2))/np.sqrt(np.mean(x[seg]**2)))
    return [g(k*PI/D) for k in range(1,D)]

def stopband(h):
    wf,H=freqz(h,worN=16384); Hn=np.abs(H)/abs(h.sum())
    return -20*np.log10(np.maximum(Hn[wf>=2*PI/D],1e-12)).max()

# verify previous "best"
h=root_nyquist(129,0.30,16.0)
rip,mx,mn=sine_gain_ripple(h)
bg=boundary_gains(h)
print("VERIFY prev best N=129 roll=0.30 beta=16:")
print(f"  real ripple={rip:.3f} max={mx:+.3f} min={mn:+.3f} stop={stopband(h):.2f}")
print("  boundary gains k=1..7:", [f"{x:+.3f}" for x in bg])
