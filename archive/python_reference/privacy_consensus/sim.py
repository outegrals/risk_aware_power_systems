import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
rng=np.random.default_rng(4)
n=6; E=[(0,1,1.0),(1,2,1.0),(2,3,1.0),(3,4,1.0),(4,5,1.0),(5,0,1.0),(1,4,1.0)]
A=np.zeros((n,n))
for i,j,w in E: A[i,j]=A[j,i]=w
L=np.diag(A.sum(1))-A; deg=A.sum(1)
x0=np.array([3.,-1.,4.,1.,-5.,9.]); xbar=x0.mean(); print("average",xbar)
res={}
# ---------- Approach 1, discrete: state decomposition
def sd_dt(x0,a0,b0,b,alpha0,K=200,eps=0.2):
    al=alpha0.copy(); be=2*x0-alpha0; AL=[al.copy()]; BE=[be.copy()]
    for k in range(K):
        Ak=a0 if k==0 else A; bk=b0 if k==0 else b
        nal=al+eps*((Ak*(al[None,:]-al[:,None])).sum(1)+bk*(be-al))
        nbe=be+eps*bk*(al-be); al,be=nal,nbe; AL.append(al.copy()); BE.append(be.copy())
    return np.array(AL),np.array(BE)
def randsym(): 
    R=np.triu(rng.uniform(-3,3,(n,n)),1)*(A>0); return R+R.T
a0=randsym(); b0=rng.uniform(-3,3,n); b=rng.uniform(0.5,1.5,n); alpha0=x0+rng.uniform(-10,10,n)
AL,BE=sd_dt(x0,a0,b0,b,alpha0); res['sd_dt']=(AL,BE)
print("SD-DT final alpha",AL[-1],"beta",BE[-1])
# privacy demo: alternative scenario indistinguishable to adversary A={1,4}? choose i=0, legit neighbor j=5
i,j,delta=0,5,2.5; eps=0.2
xh=x0.copy(); xh[i]+=delta; xh[j]-=delta
be0=2*x0-alpha0; beh0=2*xh-alpha0
# keep beta(1) and alpha(1) equal for i and j: solve b_hat(0), a_hat_ij(0)
def bhat(m):
    d=alpha0[m]-be0[m]; dh=alpha0[m]-beh0[m]
    # be(1)=be0+eps*b0*d must equal beh0+eps*bh*dh
    return (be0[m]+eps*b0[m]*d-beh0[m])/(eps*dh)
b0h=b0.copy(); b0h[i]=bhat(i); b0h[j]=bhat(j)
Dl=alpha0[j]-alpha0[i]
# alpha_i(1) equality: ah*Dl + bh*(beh0-al) = a*Dl + b*(be0-al)
ah=a0[i,j]+(b0[i]*(be0[i]-alpha0[i])-b0h[i]*(beh0[i]-alpha0[i]))/Dl
a0h=a0.copy(); a0h[i,j]=a0h[j,i]=ah
ALh,BEh=sd_dt(xh,a0h,b0h,b,alpha0)
print("privacy demo: max |alpha - alpha_hat| over all nodes/time =",np.abs(AL-ALh).max(), " beta diff at k=1:",np.abs(BE[1]-BEh[1]).max())
res['sd_demo']=(AL,ALh,x0[i],xh[i])
# leakage: all neighbours adversarial -> conservation reconstruction
recon=[]
for m in range(n):
    flow=sum(eps*sum((a0 if k==0 else A)[m,l]*(AL[k,l]-AL[k,m]) for l in range(n)) for k in range(len(AL)-1))
    recon.append(xbar-flow/2)  # alpha+beta mass: 2x(0) + sum flows = alpha(inf)+beta(inf)=2xbar
print("conservation reconstruction (needs all edge weights incl k=0):",np.round(recon,6))
# ---------- Approach 1, continuous
def sd_ct(t,X,T=1.0):
    al,be=X[:n],X[n:]
    if t<T: Aw=a0*np.sin(3*t+1); bw=b0+np.cos(2*t)
    else: Aw=A; bw=b
    return np.concatenate([(Aw*(al[None,:]-al[:,None])).sum(1)+bw*(be-al), bw*(al-be)])
s=solve_ivp(sd_ct,(0,40),np.concatenate([alpha0,2*x0-alpha0]),max_step=0.01,rtol=1e-9,atol=1e-11)
res['sd_ct']=s; print("SD-CT final",s.y[:,-1])
# ---------- Approach 2, discrete: y=x+v, x(k+1)=x(k)-eps L y(k)+f(k)
K=200; eps=0.2; phi=0.9
x=x0.copy(); X=[x.copy()]; Y=[]; F=[]
w=rng.normal(0,3,(K+1,n))
for k in range(K):
    v=phi**k*w[k]                     # transmitted mask, ->0
    f=phi**k*w[k]-(phi**(k-1)*w[k-1] if k>0 else 0)  # telescoping, sum_k f = phi^K w_K -> 0
    y=x+v; x=x-eps*L@y+f; X.append(x.copy()); Y.append(y)
X=np.array(X); Y=np.array(Y); res['z_dt']=(X,Y); print("ZS-DT final",X[-1])
# leakage via conservation when y_i and all neighbours' y observed:
rec=[xbar+eps*sum((L@Y[k])[m] for k in range(K)) for m in range(n)]
print("ZS-DT reconstruction from observed y (f has zero sum):",np.round(rec,4))
# ---------- Approach 2, continuous: y = x + v, xdot=-L y + f, v=e^{-t}c, f = d/dt(e^{-t}s(t)) style zero-integral
c=rng.normal(0,3,n); s_=rng.normal(0,3,n)
def z_ct(t,x):
    v=np.exp(-t)*c*np.cos(4*t); f=s_*np.exp(-t)*(np.cos(2*t)-2*np.sin(2*t))*0+s_*(np.exp(-t)*(1-t))  # int_0^inf (1-t)e^{-t}dt=0
    return -L@(x+v)+f
s2=solve_ivp(z_ct,(0,15),x0,max_step=0.01,rtol=1e-9,atol=1e-11); res['z_ct']=s2; print("ZS-CT final",s2.y[:,-1])
# ---------- figure
fig,ax=plt.subplots(2,2,figsize=(11,7))
ax[0,0].plot(s.t,s.y[:n].T); ax[0,0].plot(s.t,s.y[n:].T,'--'); ax[0,0].set_title('Approach 1, continuous time (solid $\\alpha$, dashed $\\beta$)')
ax[0,1].plot(AL,'-'); ax[0,1].plot(BE,'--'); ax[0,1].set_title('Approach 1, discrete time'); ax[0,1].set_xlim(0,80)
ax[1,0].plot(s2.t,s2.y.T); ax[1,0].set_title('Approach 2, continuous time ($x_i$)')
ax[1,1].plot(X); ax[1,1].set_title('Approach 2, discrete time ($x_i$)'); ax[1,1].set_xlim(0,120)
for a in ax.flat: a.axhline(xbar,color='k',lw=0.8,ls=':'); a.set_xlabel('t' if a in (ax[0,0],ax[1,0]) else 'k')
plt.tight_layout(); plt.savefig('fig_conv.pdf')
fig,ax=plt.subplots(1,1,figsize=(6,3.2))
ax.plot(AL[:40,0],'o-',ms=3,label=r'$\alpha_1(k)$, $x_1(0)=%.1f$'%x0[0]); ax.plot(ALh[:40,0],'x--',label=r'$\hat\alpha_1(k)$, $\hat x_1(0)=%.1f$'%xh[0])
ax.legend(); ax.set_xlabel('k'); ax.set_title('Two initial values, identical transmitted data'); plt.tight_layout(); plt.savefig('fig_priv.pdf')
