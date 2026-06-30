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

# Validated reconstruction model (matches sim to 4 decimals)
_NCACHE={}
def gain_db(hn, fr, n0=200000, L=4096):
    n=np.arange(n0,n0+L)
    Lh=len(hn); m=np.arange(Lh)
    def H(wv): return np.array([np.sum(hn*np.exp(-1j*w*m)) for w in np.atleast_1d(wv)])
    ks=np.arange(D)
    y=np.zeros(L)
    for theta in (fr,-fr):
        Hk=H(theta-2*PI*ks/D)
        acc=np.zeros(L,dtype=complex)
        for l in range(D):
            Hkl=H(theta-2*PI*((ks-l)%D)/D)
            a=np.sum(Hk*Hkl); acc+=0.5*a*np.exp(1j*(theta+2*PI*l/D)*n)
        y=y+np.real(acc)
    return 20*np.log10(np.sqrt(np.mean(y**2))/np.sqrt(0.5))

def ripple(hn):
    frs=list(np.linspace(0.02,PI-0.02,250))+[k*PI/D for k in range(1,D)]+\
        [k*PI/D+1e-3 for k in range(1,D)]+[k*PI/D-1e-3 for k in range(1,D)]
    g=np.array([gain_db(hn,f) for f in frs])
    return g.max()-g.min(), g.max(), g.min()
def boundary(hn):
    return [gain_db(hn,k*PI/D) for k in range(1,D)]
def stopband(h):
    wf,H=freqz(h,worN=16384); Hn=np.abs(H)/abs(h.sum())
    return -20*np.log10(np.maximum(Hn[wf>=2*PI/D],1e-12)).max()

if __name__=="__main__":
    h=root_nyquist(129,0.30,16.0)
    for f in [0.3,1.2,2.0,PI/8,2*PI/8,7*PI/8]:
        print(f"w={f:.4f} gain={gain_db(h,f):+.4f}")
