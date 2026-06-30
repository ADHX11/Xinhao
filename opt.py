import numpy as np
from scipy.signal import freqz
from scipy.optimize import least_squares
D=8; PI=np.pi

def root_nyquist(N, rolloff, beta):
    M=16384; w=np.linspace(0,PI,M); wc,bw=PI/D, rolloff*PI/D
    P=np.zeros(M); P[w<=wc-bw]=1.0
    tr=(w>=wc-bw)&(w<=wc+bw); P[tr]=0.5*(1+np.cos(PI*(w[tr]-(wc-bw))/(2*bw)))
    mag=np.sqrt(P); full=np.concatenate([mag,mag[-2:0:-1]])
    h=np.fft.fftshift(np.fft.ifft(full).real); c=len(h)//2
    h=h[c-N//2:c+N//2+1]*np.kaiser(N,beta); return h/h.sum()

MM=1<<16
def Hwhole(hn):  # H at 2pi m/MM, m=0..MM-1
    return np.fft.fft(hn, MM)

def gains_lin(hn, frs):
    H=Hwhole(hn); ks=np.arange(D); frs=np.atleast_1d(frs)
    out=np.zeros(len(frs))
    for i,w0 in enumerate(frs):
        # build output spectrum coefficients
        coeff={}
        for sign in (1,-1):
            ww=sign*w0
            idxk=np.round(((ww-2*PI*ks/D)%(2*PI))/(2*PI)*MM).astype(int)%MM
            Hk=H[idxk]
            for l in range(D):
                idxl=np.round(((ww-2*PI*((ks-l)%D)/D)%(2*PI))/(2*PI)*MM).astype(int)%MM
                a=np.sum(Hk*H[idxl]); f=round(((ww+2*PI*l/D)%(2*PI)),5)
                coeff[f]=coeff.get(f,0)+0.5*a
        p=0.5*sum(abs(c)**2 for c in coeff.values())
        out[i]=10*np.log10(p/0.5)
    return out

def sim_g(h,fr):
    N=len(h); n=np.arange(N); hk=np.array([h*np.exp(1j*2*PI*k*n/D) for k in range(D)])
    L=16384;x=np.cos(fr*np.arange(L));y=np.zeros(L,dtype=complex)
    for k in range(D):
        sub=np.convolve(x,hk[k])[:L];sd=np.zeros_like(sub);sd[::D]=sub[::D];y+=np.convolve(sd,hk[k])[:L]
    y=np.real(y)*D;seg=slice(L//2,L//2+4096)
    return 20*np.log10(np.sqrt(np.mean(y[seg]**2))/np.sqrt(np.mean(x[seg]**2)))

def stopband(h):
    wf,H=freqz(h,worN=16384); Hn=np.abs(H)/abs(h.sum())
    return -20*np.log10(np.maximum(Hn[wf>=2*PI/D],1e-12)).max()

# validate gains_lin
h0=root_nyquist(129,0.30,16.0)
print("validate gains_lin vs sim:")
for f in [0.3,1.2,2.0,PI/8,2*PI/8,7*PI/8]:
    print(f"  w={f:.4f} lin={gains_lin(h0,[f])[0]:+.4f} sim={sim_g(h0,f):+.4f}")
