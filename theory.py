import numpy as np
D=8; PI=np.pi
from scipy.signal import freqz
def root_nyquist(N, rolloff, beta):
    M=16384; w=np.linspace(0,PI,M); wc,bw=PI/D, rolloff*PI/D
    P=np.zeros(M); P[w<=wc-bw]=1.0
    tr=(w>=wc-bw)&(w<=wc+bw); P[tr]=0.5*(1+np.cos(PI*(w[tr]-(wc-bw))/(2*bw)))
    mag=np.sqrt(P); full=np.concatenate([mag,mag[-2:0:-1]])
    h=np.fft.fftshift(np.fft.ifft(full).real); c=len(h)//2
    h=h[c-N//2:c+N//2+1]*np.kaiser(N,beta); return h/h.sum()

def H(hn,wv):
    m=np.arange(len(hn)); return np.array([np.sum(hn*np.exp(-1j*w*m)) for w in np.atleast_1d(wv)])

# At w0=pi/D, enumerate ALL output components and their frequencies, show which land on +-w0
def dump(hn,w0):
    ks=np.arange(D); print(f"--- w0={w0:.5f} ---")
    comp={}
    for s in (1,-1):
        Hk=H(hn,s*w0-2*PI*ks/D)
        for l in range(D):
            Hkl=H(hn,s*w0-2*PI*((ks-l)%D)/D)
            a=0.5*np.sum(Hk*Hkl)[0] if False else 0.5*np.sum(Hk*Hkl)
            f=((s*w0+2*PI*l/D)%(2*PI))
            comp.setdefault(round(f,5),[]).append((s,l,a))
    for f in sorted(comp):
        tot=sum(c[2] for c in comp[f])
        tags=",".join(f"(s={c[0]},l={c[1]}:{abs(c[2]):.3f})" for c in comp[f])
        mark="<-- signal freq" if (round(f,5)==round(w0%(2*PI),5) or round(f,5)==round((-w0)%(2*PI),5)) else ""
        print(f" f={f:.5f} |sum|={abs(tot):.4f}  {tags} {mark}")

h=root_nyquist(129,0.30,16.0)
dump(h,PI/8)
print(); dump(h,2*PI/8)
# theoretical: |H(pi/D)|^2 value
print("\n|H(pi/D)|^2 =",abs(H(h,PI/8)[0])**2)
