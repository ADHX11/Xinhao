import numpy as np
from scipy.signal import freqz
from scipy.optimize import minimize
D=8; PI=np.pi

def root_nyquist(N, rolloff, beta):
    M=16384; w=np.linspace(0,PI,M); wc,bw=PI/D, rolloff*PI/D
    P=np.zeros(M); P[w<=wc-bw]=1.0
    tr=(w>=wc-bw)&(w<=wc+bw); P[tr]=0.5*(1+np.cos(PI*(w[tr]-(wc-bw))/(2*bw)))
    mag=np.sqrt(P); full=np.concatenate([mag,mag[-2:0:-1]])
    h=np.fft.fftshift(np.fft.ifft(full).real); c=len(h)//2
    h=h[c-N//2:c+N//2+1]*np.kaiser(N,beta); return h/h.sum()

class GainEval:
    """Vectorized single-tone steady-state gain over a fixed freq grid."""
    def __init__(self,N,grid):
        self.N=N; self.grid=grid; m=np.arange(N)
        # collect all H-eval freqs: s*w0 - 2pi k/D
        self.signs=[1.0,-1.0]
        self.ks=np.arange(D)
        # build list of (w0_idx, sign_idx) -> matrix of Hk over k
        # We'll compute H at freqs[w0,sign,k] = s*w0 - 2pi k/D
        W=[]
        for w0 in grid:
            for s in self.signs:
                for k in self.ks:
                    W.append(s*w0-2*PI*k/D)
        W=np.array(W)
        self.E=np.exp(-1j*np.outer(W,m))   # (len, N)
        self.shape=(len(grid),2,D)
    def gains(self,hn):
        H=(self.E@hn).reshape(self.shape)   # H[w,sgn,k]
        out=np.zeros(len(self.grid))
        for wi,w0 in enumerate(self.grid):
            coeff={}
            for si,s in enumerate(self.signs):
                Hk=H[wi,si]   # (D,)
                for l in range(D):
                    Hkl=Hk[(self.ks-l)%D]
                    a=np.sum(Hk*Hkl)
                    f=round(((s*w0+2*PI*l/D)%(2*PI)),5)
                    coeff[f]=coeff.get(f,0)+0.5*a
            p=0.5*sum(abs(c)**2 for c in coeff.values())
            out[wi]=10*np.log10(p/0.5)
        return out

def make_grid():
    g=list(np.linspace(0.02,PI-0.02,180))
    for k in range(1,D):
        b=k*PI/D
        g+=[b,b+1e-3,b-1e-3,b+5e-3,b-5e-3]
    return np.array(sorted(set(g)))

def stopband(h):
    wf,H=freqz(h,worN=16384); Hn=np.abs(H)/abs(h.sum())
    return -20*np.log10(np.maximum(Hn[wf>=2*PI/D],1e-12)).max()

def stopband_pen(hn):
    # penalty: max |H| in stopband (w>=2pi/D), normalized
    M=4096; w=np.linspace(0,PI,M); m=np.arange(len(hn))
    H=np.abs((np.exp(-1j*np.outer(w,m)))@hn)
    sb=H[w>=2*PI/D].max()
    return sb  # want <=1e-3 for 60dB

def optimize(N, roll0, beta0, w_stop=200.0, iters=400):
    h0=root_nyquist(N,roll0,beta0)
    half=N//2
    x0=h0[:half+1].copy()      # symmetric: taps 0..center
    grid=make_grid()
    ge=GainEval(N,grid)
    def expand(x):
        h=np.concatenate([x, x[-2::-1]])
        return h/h.sum()
    def obj(x):
        h=expand(x)
        g=ge.gains(h)
        ripple=g.max()-g.min()
        sb=stopband_pen(h)
        pen=w_stop*max(0.0, sb-1e-3)**1  # 1e-3 ~ 60dB
        return ripple + pen*1000
    res=minimize(obj,x0,method='Nelder-Mead',
                 options={'maxiter':iters*len(x0),'maxfev':iters*len(x0),'xatol':1e-9,'fatol':1e-6})
    h=expand(res.x)
    return h

if __name__=="__main__":
    grid=make_grid()
    for N in [129,161,193]:
        h0=root_nyquist(N,0.30,16.0)
        ge=GainEval(N,grid)
        g0=ge.gains(h0); r0=g0.max()-g0.min()
        print(f"N={N} start: ripple={r0:.3f} stop={stopband(h0):.1f}")
        h=optimize(N,0.30,16.0,iters=250)
        g=ge.gains(h);
        bnd=[ge.gains(h)[np.argmin(np.abs(grid-k*PI/D))] for k in range(1,D)]
        print(f"  opt: ripple={g.max()-g.min():.3f} max={g.max():+.3f} min={g.min():+.3f} stop={stopband(h):.1f}")
        print(f"  boundaries k1..7:", [f"{b:+.3f}" for b in bnd])
