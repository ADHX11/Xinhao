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
    gains=[]
    for fr in np.linspace(0.05, PI-0.05, 120):
        L=8192; x=np.cos(fr*np.arange(L)); y=np.zeros(L,dtype=complex)
        for k in range(D):
            sub=np.convolve(x,hk[k])[:L]; sd=np.zeros_like(sub); sd[::D]=sub[::D]; y+=np.convolve(sd,hk[k])[:L]
        y=np.real(y)*D; seg=slice(L//2,L//2+2048)
        gains.append(20*np.log10(np.sqrt(np.mean(y[seg]**2))/np.sqrt(np.mean(x[seg]**2))))
    gains=np.array(gains); return gains.max()-gains.min(), gains.max(), gains.min()

def stopband(h):
    wf,H=freqz(h,worN=16384); Hn=np.abs(H)/abs(h.sum())
    return -20*np.log10(np.maximum(Hn[wf>=2*PI/D],1e-12)).max()

results=[]
for N in [129,161,193,257]:
    for rolloff in np.round(np.arange(0.30,1.001,0.05),3):
        for beta in np.round(np.arange(6.0,16.01,1.0),2):
            h=root_nyquist(N,rolloff,beta)
            rip,mx,mn=sine_gain_ripple(h)
            sb=stopband(h)
            results.append((N,rolloff,beta,rip,mx,mn,sb))

# filter passing
passing=[r for r in results if r[3]<=1.0 and r[6]>=60.0]
passing.sort(key=lambda r:(r[0], r[3]))
print("=== PASSING (ripple<=1.0 & stopband>=60) sorted by N then ripple ===")
for r in passing[:25]:
    print(f"N={r[0]:3d} roll={r[1]:.2f} beta={r[2]:4.1f} | ripple={r[3]:.3f}dB max={r[4]:+.3f} min={r[5]:+.3f} stop={r[6]:.2f}dB")

print("\n=== BEST per N (min ripple among stopband>=60) ===")
for N in [129,161,193,257]:
    sub=[r for r in results if r[0]==N and r[6]>=60.0]
    if sub:
        b=min(sub,key=lambda r:r[3])
        print(f"N={N}: roll={b[1]:.2f} beta={b[2]:.1f} ripple={b[3]:.3f} max={b[4]:+.3f} min={b[5]:+.3f} stop={b[6]:.2f}")
    else:
        print(f"N={N}: no config with stopband>=60")
