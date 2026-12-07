function lnccb_fig9()
% LNCCB_FIG9  Draws the LNC-CB framework diagram (Figure 9 of the report).
% Run:  lnccb_fig9      Output: Fig9_LNCCB_framework.png in the current folder.
FN='Times New Roman'; FS=8.2;
W=5.2; H=4.315;
fig=figure('Units','inches','Position',[1 1 W H],'Color','w');
ax=axes('Parent',fig,'Units','normalized','Position',[0 0 1 1]);
set(ax,'XLim',[0 W],'YLim',[0 H],'YDir','reverse');
axis(ax,'off'); hold(ax,'on');
grey=[0.88 0.88 0.88]; lgrey=[0.95 0.95 0.95]; wh=[1 1 1];

% inputs
blk(ax,0.68,0.40,1.15,0.52,{'Weather','{\it V}, {\it C}_{n}^{2}'},grey,FN,7.8);
blk(ax,1.93,0.40,1.15,0.52,{'Geometry','{\it d}, \theta, {\it D}_{t}, {\it D}_{r}, \eta'},grey,FN,7.8);
blk(ax,3.18,0.40,1.15,0.52,{'Hardware','{\it P}_{t}, {\it R}, {\it B}, {\it T}, {\it F}, {\it R}_{L}'},grey,FN,7.8);
blk(ax,4.43,0.40,1.15,0.52,{'Ambient','{\it P}_{bg}, FOV, \Delta\lambda'},grey,FN,7.8);
% layers
blk(ax,1.45,1.15,2.50,0.62,{'L1  Deterministic loss','{\it h}_{det}  (Eqs. 6-9, 15)'},wh,FN,FS);
blk(ax,1.45,2.00,2.50,0.62,{'L2  Stochastic fading','\langle{\it h}\rangle, \sigma_{h}^{2}, {\it h}_{q}  (Eqs. 10-14, 16, 22)'},wh,FN,FS);
blk(ax,4.00,1.50,2.00,0.90,{'L3  Ambient and','receiver noise','\sigma^{2}, {\it P}_{b}^{*}, \Xi  (Eqs. 17-20)'},wh,FN,FS);
blk(ax,2.60,2.85,3.20,0.58,{'Loss-noise coupling (Eq. 21)','\gamma_{eff} = ({\it R h}_{q}{\it P}_{t})^{2} / [\sigma_{sh}^{2}({\it h}_{q}) + \sigma_{th}^{2}]'},lgrey,FN,FS);
blk(ax,2.45,3.50,2.90,0.58,{'L4  Capacity and BER limits','{\it C}, BER_{M}, \gamma_{req}, {\it C}_{\epsilon}, {\it d}_{max}  (Eqs. 23-26)'},wh,FN,FS);
blk(ax,4.52,3.50,0.95,0.58,{'Design targets','\epsilon, {\it P}_{out}, set M'},grey,FN,7.8);
blk(ax,1.35,4.10,2.30,0.38,{'Outputs: {\it C}_{\epsilon}, {\it d}_{max}, link margin'},lgrey,FN,7.8);
blk(ax,3.85,4.10,2.20,0.38,{'Adaptive controller (Algorithm 1)'},wh,FN,7.8);

% arrows
arr(ax,[0.68 0.66],[0.68 0.84],'-');
arr(ax,[1.93 0.66],[1.93 0.84],'-');
plot(ax,[0.105 0.10 0.10],[0.40 0.40 2.00],'k','LineWidth',0.9);
arr(ax,[0.10 2.00],[0.20 2.00],'-');
arr(ax,[1.45 1.46],[1.45 1.69],'-');
text(ax,1.52,1.58,'{\it h}_{det}','FontName',FN,'FontSize',7.6);
arr(ax,[3.18 0.66],[3.48 1.05],'-');
arr(ax,[4.43 0.66],[4.43 1.05],'-');
arr(ax,[2.70 2.00],[3.00 1.85],'-');
text(ax,2.82,2.17,'{\it h}_{q}','FontName',FN,'FontSize',7.6);
arr(ax,[1.45 2.31],[1.45 2.56],'-');
arr(ax,[3.90 1.95],[3.90 2.56],'-');
arr(ax,[2.45 3.14],[2.45 3.21],'-');
arr(ax,[4.045 3.50],[3.90 3.50],'-');
arr(ax,[1.35 3.79],[1.35 3.91],'-');
arr(ax,[2.50 4.10],[2.75 4.10],'-');
plot(ax,[4.95 5.12 5.12 3.18],[4.10 4.10 0.06 0.06],'k--','LineWidth',0.9);
arr(ax,[3.18 0.06],[3.18 0.14],'--');
text(ax,5.08,2.5,'feedback: {\it M}, {\it P}_{t}, link selection','FontName',FN,'FontSize',7.4,'Rotation',90,'HorizontalAlignment','right');

set(fig,'PaperUnits','inches','PaperSize',[W H],'PaperPosition',[0 0 W H]);
print(fig,'-dpng','-r412','Fig9_LNCCB_framework.png');
end

function blk(ax,x,y,w,h,lines,fc,FN,fs)
rectangle(ax,'Position',[x-w/2 y-h/2 w h],'FaceColor',fc,'EdgeColor','k','LineWidth',0.9);
text(ax,x,y,lines,'HorizontalAlignment','center','VerticalAlignment','middle','FontName',FN,'FontSize',fs,'Interpreter','tex');
end

function arr(ax,p,q,ls)
d=q-p; L=sqrt(sum(d.^2)); u=d/L; n=[-u(2) u(1)];
hl=0.09; hw=0.032; base=q-hl*u;
plot(ax,[p(1) base(1)],[p(2) base(2)],'k','LineStyle',ls,'LineWidth',0.9);
patch(ax,[q(1) base(1)+hw*n(1) base(1)-hw*n(1)],[q(2) base(2)+hw*n(2) base(2)-hw*n(2)],'k','EdgeColor','k');
end
