function lnccb_model()
% LNCCB_MODEL  LNC-CB model: prints required SNR and maximum range (Tables 11 and 13)
% and draws Figure 10 (adaptive-rate envelope and fading-averaged OOK BER).
% Run:  lnccb_model      Output: Fig10_LNCCB.png in the current folder.
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman');
P.lam=1550e-9; P.Pt=0.1; P.Dt=0.02; P.th=1e-3; P.Dr=0.10; P.sth=1e-4;
P.eta=0.8; P.R=0.9; P.B=1.25e9; P.RL=100; P.F=3; P.T=300; P.Id=10e-9; P.Pbg=1e-6;
sc(1).name='Clear'; sc(1).V=23;  sc(1).Cn2=1e-14;
sc(2).name='Haze';  sc(2).V=4;   sc(2).Cn2=5e-15;
sc(3).name='Fog';   sc(3).V=0.5; sc(3).Cn2=1e-15;
eps0=1e-9; Pout=1e-3; Ms=[2 4 8 16];

fprintf('Required SNR (dB), Eq. 25\n');
for e=[1e-6 1e-9 1e-12]
    fprintf('eps=%g: ',e);
    for m=1:4, fprintf('%.1f ',10*log10(gam_req(e,Ms(m)))); end
    fprintf('\n');
end

d=5:1:12000;
fprintf('\nMaximum range (m) for M=2,4,8,16 and mean-gain OOK\n');
dmaxOOK=zeros(1,3);
for s=1:3
    out=zeros(1,4);
    for m=1:4, out(m)=rng_for(d,sc(s),P,Ms(m),eps0,Pout,false); end
    meanR=rng_for(d,sc(s),P,2,eps0,Pout,true);
    dmaxOOK(s)=out(1);
    fprintf('%-6s %6d %6d %6d %6d | mean-gain %6d\n',sc(s).name,out(1),out(2),out(3),out(4),meanR);
end

dd=25:25:2600; dd2=100:20:2600;
sty={'-','--','-.'}; mk={'o','s','^'};
fig=figure('Units','inches','Position',[1 1 6.2 3.148],'Color','w');
subplot(1,2,1); hold on; hl=zeros(1,3);
for s=1:3
    C=zeros(size(dd));
    for i=1:numel(dd)
        c=chainq(dd(i),sc(s),P,Pout); g=snr_eff(c.hq,P); best=0;
        for m=1:4
            if g>=gam_req(eps0,Ms(m)), best=log2(Ms(m)); end
        end
        C(i)=(1-Pout)*P.B*best/1e9;
    end
    hl(s)=stairs(dd,C,sty{s},'Color','k','LineWidth',1.3);
    if s==1, fc='k'; else, fc='w'; end
    plot(dmaxOOK(s),0,mk{s},'Color','k','MarkerFaceColor',fc,'MarkerSize',6,'Clipping','off');
end
xlabel('Link distance {\it d} (m)'); ylabel('BER-constrained capacity {\it C}_{\epsilon} (Gb/s)');
title('(a) Adaptive-rate envelope','FontWeight','normal');
xlim([0 2700]); ylim([0 6]); box off;
legend(hl,{'Clear','Haze','Fog'},'Location','northeast','Box','off');

subplot(1,2,2);
b=zeros(3,numel(dd2));
for s=1:3
    for i=1:numel(dd2), b(s,i)=avg_ber(dd2(i),sc(s),P,Pout); end
end
semilogy(dd2,max(b(1,:),1e-14),sty{1},'Color','k','LineWidth',1.3); hold on;
semilogy(dd2,max(b(2,:),1e-14),sty{2},'Color','k','LineWidth',1.3);
semilogy(dd2,max(b(3,:),1e-14),sty{3},'Color','k','LineWidth',1.3);
semilogy([0 2700],[1e-9 1e-9],':k');
xlabel('Link distance {\it d} (m)'); ylabel('Fading-averaged OOK BER');
title('(b) BER operating limit','FontWeight','normal');
xlim([0 2700]); ylim([1e-12 1]); box off;

set(fig,'PaperUnits','inches','PaperSize',[6.2 3.148],'PaperPosition',[0 0 6.2 3.148]);
print(fig,'-dpng','-r330','Fig10_LNCCB.png');
end

function y=qfun(x), y=0.5*erfc(x/sqrt(2)); end
function x=qinv(p), x=sqrt(2)*erfcinv(2*p); end
function g=gam_req(e,M), g=((M-1)*qinv(e*M*log2(M)/(2*(M-1))))^2; end
function b=ber_pam(g,M), b=2*(M-1)/(M*log2(M))*qfun(sqrt(g)/(M-1)); end

function s=kim_sig(V,lam)
if V>50, q=1.6; elseif V>6, q=1.3; elseif V>1, q=0.16*V+0.34; elseif V>0.5, q=V-0.5; else, q=0; end
s=3.91/V*(lam/550)^(-q);
end

function c=chainq(d,s,P,Pout)
k=2*pi/P.lam;
hgeo=min(1,(P.Dr/(P.Dt+P.th*d))^2);
hatm=exp(-kim_sig(s.V,P.lam*1e9)*d/1e3);
hdet=P.eta*hgeo*hatm;
s2R=1.23*s.Cn2*k^(7/6)*d^(11/6);
al=1/(exp(0.49*s2R/(1+1.11*s2R^(6/5))^(7/6))-1);
be=1/(exp(0.51*s2R/(1+0.69*s2R^(6/5))^(5/6))-1);
sI2=1/al+1/be+1/(al*be);
w=P.th*d/2; aa=P.Dr/2; v=sqrt(pi/2)*aa/w;
w2=w^2*sqrt(pi)*erf(v)/(2*v*exp(-v^2));
xi2=w2/(4*(P.sth*d)^2);
c.hbar=hdet*xi2/(xi2+1);
c.var=hdet^2*((1+sI2)*xi2/(xi2+2)-(xi2/(xi2+1))^2);
c.k=c.hbar^2/c.var;
c.hq=c.hbar*gammaincinv(Pout,c.k)/c.k;
end

function g=snr_eff(h,P)
q=1.602176634e-19; kB=1.380649e-23;
sh=2*q*P.B*(P.R*(h*P.Pt+P.Pbg)+P.Id);
th=4*kB*P.T*P.F*P.B/P.RL;
g=(P.R*h*P.Pt)^2/(sh+th);
end

function dm=rng_for(d,s,P,M,e,Pout,useMean)
req=gam_req(e,M); dm=0;
for i=1:numel(d)
    c=chainq(d(i),s,P,Pout);
    if useMean, h=c.hbar; else, h=c.hq; end
    if snr_eff(h,P)>=req, dm=d(i); else, break; end
end
end

function b=avg_ber(d,s,P,Pout)
c=chainq(d,s,P,Pout);
lu=linspace(-40,log(1-1e-12),3001); u=exp(lu);
h=max(c.hbar*gammaincinv(u,c.k)/c.k,1e-300);
g=zeros(size(h));
for i=1:numel(h), g(i)=snr_eff(h(i),P); end
b=trapz(lu,ber_pam(g,2).*u);
end
