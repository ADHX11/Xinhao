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

def H_at(hn, wv):
    n=np.arange(len(hn))
    return np.array([np.sum(hn*np.exp(-1j*w*n)) for w in np.atleast_1d(wv)])

# exact RMS gain (closed-form, fast): input cos(w0 n)
def gain_exact(hn, w0):
    ks=np.arange(D)
    Hp=H_at(hn, w0-2*PI*ks/D)   # H(w0-2pi k/D)
    Hm=H_at(hn,-w0-2*PI*ks/D)
    coeffs={}  # freq(rounded) -> complex
    for l in range(D):
        Hpl=H_at(hn, w0-2*PI*((ks-l)%D)/D)  # need H(w0-2pi(k-l)/D); periodic 2pi so mod D ok
        a=np.sum(Hp*Hpl); f=( (w0+2*PI*l/D)%(2*PI))
        coeffs[round(f,6)]=coeffs.get(round(f,6),0)+0.5*a
        Hml=H_at(hn,-w0-2*PI*((ks-l)%D)/D)
        a2=np.sum(Hm*Hml); f2=((-w0+2*PI*l/D)%(2*PI))
        coeffs[round(f2,6)]=coeffs.get(round(f2,6),0)+0.5*a2
    msq=0.5*sum(abs(c)**2 for c in coeffs.values())
    return 10*np.log10(msq/0.5)

# also decomposition: power per alias-shift l (using window-free)
def alias_power(hn, w0):
    ks=np.arange(D)
    Hp=H_at(hn, w0-2*PI*ks/D)
    out=[]
    for l in range(D):
        Hpl=H_at(hn, w0-2*PI*((ks-l)%D)/D)
        out.append(abs(np.sum(Hp*Hpl)))
    return out  # l=0 direct, l!=0 alias magnitudes

def sim_g(h,fr):
    N=len(h); n=np.arange(N); hk=np.array([h*np.exp(1j*2*PI*k*n/D) for k in range(D)])
    L=16384;x=np.cos(fr*np.arange(L));y=np.zeros(L,dtype=complex)
    for k in range(D):
        sub=np.convolve(x,hk[k])[:L];sd=np.zeros_like(sub);sd[::D]=sub[::D];y+=np.convolve(sd,hk[k])[:L]
    y=np.real(y)*D;seg=slice(L//2,L//2+4096)
    return 20*np.log10(np.sqrt(np.mean(y[seg]**2))/np.sqrt(np.mean(x[seg]**2)))

h=root_nyquist(129,0.30,16.0)
print("validate gain_exact vs sim:")
for f in [0.3,1.2, PI/8, 2*PI/8, 7*PI/8]:
    print(f"  w={f:.4f}: exact={gain_exact(h,f):+.4f} sim={sim_g(h,f):+.4f}")
print("\nalias |a_l| at w=pi/D (odd boundary, peak):")
print(" ", [f"{x:.4f}" for x in alias_power(h,PI/8)])
print("alias |a_l| at w=2pi/D (even boundary, flat):")
print(" ", [f"{x:.4f}" for x in alias_power(h,2*PI/8)])
