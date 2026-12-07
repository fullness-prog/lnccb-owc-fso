import numpy as np
from scipy.stats import gamma as G, norm
from scipy.special import erf
q=1.602176634e-19; kB=1.380649e-23
def qinv(p): return norm.isf(p)
def gg_params(s2R):
    a=1/(np.exp(0.49*s2R/(1+1.11*s2R**(6/5))**(7/6))-1)
    b=1/(np.exp(0.51*s2R/(1+0.69*s2R**(6/5))**(5/6))-1)
    return a,b
def kim_sigma(V,lam=1550):
    if V>50:qq=1.6
    elif V>6:qq=1.3
    elif V>1:qq=0.16*V+0.34
    elif V>0.5:qq=V-0.5
    else:qq=0
    return 3.91/V*(lam/550)**(-qq)   # 1/km
P=dict(lam=1550e-9,Pt=0.1,Dt=0.02,th=1e-3,Dr=0.10,sth=1e-4,eta=0.8,R=0.9,B=1.25e9,RL=100,F=3,T=300,Id=10e-9,Pbg=1e-6)
SC={'Clear':(23,1e-14),'Haze':(4,5e-15),'Fog':(0.5,1e-15)}
def chain(d,V,Cn2,p=P,Pout=1e-3,wmode='half'):
    k=2*np.pi/p['lam']
    hgeo=min(1,(p['Dr']/(p['Dt']+p['th']*d))**2)
    hatm=np.exp(-kim_sigma(V)*d/1e3)
    hdet=p['eta']*hgeo*hatm
    s2R=1.23*Cn2*k**(7/6)*d**(11/6)
    a,b=gg_params(s2R); sI2=1/a+1/b+1/(a*b)
    w=(p['th']*d+(p['Dt'] if wmode=='full' else 0))/2
    aa=p['Dr']/2; v=np.sqrt(np.pi/2)*aa/w
    w2=w**2*np.sqrt(np.pi)*erf(v)/(2*v*np.exp(-v**2))
    xi2=w2/(4*(p['sth']*d)**2)
    hbar=hdet*xi2/(xi2+1)
    var=hdet**2*((1+sI2)*xi2/(xi2+2)-(xi2/(xi2+1))**2)
    kk=hbar**2/var
    hq=hbar*G.ppf(Pout,kk,scale=1/kk)
    return dict(hdet=hdet,hbar=hbar,var=var,hq=hq,xi2=xi2,sI2=sI2,s2R=s2R)
def snr(h,p=P):
    sh=2*q*p['B']*(p['R']*(h*p['Pt']+p['Pbg'])+p['Id'])
    th=4*kB*p['T']*p['F']*p['B']/p['RL']
    return (p['R']*h*p['Pt'])**2/(sh+th)
def greq(eps,M): return ((M-1)*qinv(eps*M*np.log2(M)/(2*(M-1))))**2
def ber(g,M): return 2*(M-1)/(M*np.log2(M))*norm.sf(np.sqrt(g)/(M-1))
def dmax(sc,M,eps=1e-9,Pout=1e-3,mean=False):
    V,C=SC[sc]; ds=np.arange(5,12000,1.0)
    ok=[]
    for d in ds:
        c=chain(d,V,C,Pout=Pout); h=c['hbar'] if mean else c['hq']
        ok.append(snr(h)>=greq(eps,M))
    ok=np.array(ok)
    idx=np.where(~ok)[0]
    return ds[idx[0]-1] if len(idx) else ds[-1]
if __name__=='__main__':
    for eps in (1e-6,1e-9,1e-12):
        print(eps,[round(10*np.log10(greq(eps,M)),1) for M in (2,4,8,16)])
    for sc in SC:
        print(sc,[dmax(sc,M) for M in (2,4,8,16)], dmax(sc,2,mean=True))
    c=chain(1000,23,1e-14);print(c, snr(c['hq']))
