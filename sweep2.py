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

# Fast analytic gain via high-res whole-circle FFT of H, then combine alias terms.
def make_H(hn, MM=1<<20):
    H=np.fft.fft(hn, MM)   # H[m]=H(e^{j 2pi m/MM})
    return H, MM
def gains_at(hn, frs, Hc=None):
    if Hc is None: Hc=make_H(hn)
    H,MM=Hc
    ks=np.arange(D)
    def comps(theta):
        # H(theta-2pi k/D)
        idx=np.round(((theta-2*PI*ks/D)%(2*PI))/(2*PI)*MM).astype(int)%MM
        Hk=H[idx]
        amps=np.zeros(D,dtype=complex); freqs=np.zeros(D)
        for l in range(D):
            idx2=np.round(((theta-2*PI*(ks-l)/D)%(2*PI))/(2*PI)*MM).astype(int)%MM
            amps[l]=np.sum(Hk*H[idx2]); freqs[l]=theta+2*PI*l/D
        return freqs,amps
    n=np.arange(200000,204096)
    out=[]
    for fr in frs:
        f1,a1=comps(fr); f2,a2=comps(-fr)
        y=np.zeros(len(n),dtype=complex)
        for f,a in zip(f1,a1): y+=0.5*a*np.exp(1j*f*n)
        for f,a in zip(f2,a2): y+=0.5*a*np.exp(1j*f*n)
        y=np.real(y); out.append(20*np.log10(np.sqrt(np.mean(y**2))/np.sqrt(0.5)))
    return np.array(out)

def ripple(hn):
    Hc=make_H(hn)
    frs=list(np.linspace(0.02,PI-0.02,400))+[k*PI/D for k in range(1,D)]+[k*PI/D+1e-3 for k in range(1,D)]+[k*PI/D-1e-3 for k in range(1,D)]
    g=gains_at(hn,frs,Hc)
    return g.max()-g.min(), g.max(), g.min()
def boundary_gains(hn):
    return gains_at(hn,[k*PI/D for k in range(1,D)])
def stopband(h):
    wf,H=freqz(h,worN=16384); Hn=np.abs(H)/abs(h.sum())
    return -20*np.log10(np.maximum(Hn[wf>=2*PI/D],1e-12)).max()

results=[]
for N in [129,161,193,257,385]:
    for rolloff in np.round(np.arange(0.20,1.001,0.05),3):
        for beta in np.round(np.arange(6.0,18.01,1.5),2):
            h=root_nyquist(N,rolloff,beta)
            rip,mx,mn=ripple(h); sb=stopband(h)
            results.append((N,rolloff,beta,rip,mx,mn,sb))

passing=[r for r in results if r[3]<=1.0 and r[6]>=60.0]
passing.sort(key=lambda r:(r[0],r[3]))
print("=== PASSING ripple<=1.0 & stop>=60 ===")
for r in passing[:20]:
    print(f"N={r[0]:3d} roll={r[1]:.2f} beta={r[2]:4.1f}|rip={r[3]:.3f} max={r[4]:+.3f} min={r[5]:+.3f} stop={r[6]:.1f}")
print("\n=== BEST(min ripple, stop>=60) per N ===")
for N in [129,161,193,257,385]:
    sub=[r for r in results if r[0]==N and r[6]>=60.0]
    b=min(sub,key=lambda r:r[3])
    print(f"N={N}: roll={b[1]:.2f} beta={b[2]:.1f} rip={b[3]:.3f} max={b[4]:+.3f} min={b[5]:+.3f} stop={b[6]:.1f}")
