function Figure4_1_Diagram()
%% ============================================================
%  Figure4_1_Diagram.m           (Figure 4.1 of the thesis)
%  Block diagram of the FF-LHC control loop with self-sensing: feed-forward
%  path (navy), resistance feedback (orange) and the oracle bypass (dashed
%  gray). It is a drawing; no simulation is run.
%
%  Run : type Figure4_1_Diagram in MATLAB R2018a or later.
%        The figure is only displayed; nothing is saved to disk.
% ============================================================

%% 1) Colors, font size and drawing area
navy = [0.09 0.14 0.24]; orange = [0.89 0.33 0.13]; gray = [0.42 0.47 0.55];
fs = 9.5;
figure('Color','w','Units','centimeters','Position',[2 2 21 9.5]);
axes('Position',[0 0 1 1]); hold on; axis([0 180 0 82]); axis off;

%% 2) Blocks: [x y width height], fill, edge, line width, text lines
draw_block([2 50 22 16],  'w', navy,  1.0,navy,fs,    {'\textbf{Target rate}','$\dot{T}_{\mathrm{target}}$'});
draw_block([32 46 40 24], navy,navy,  1.0,'w', fs,    {'\textbf{FF-LHC controller}','$I_{\mathrm{ff}}(\hat{T},\hat{\xi})$','inverts the energy balance'});
draw_block([80 50 26 16], 'w', navy,  1.0,navy,fs,    {'\textbf{Current driver}','$0 \le I_{\mathrm{ff}} \le 0.4$ A'});
draw_block([114 46 44 24],navy,navy,  1.0,'w', fs,    {'\textbf{SMA wire (plant)}','Joule heating, Liang--Rogers','phase transformation'});
draw_block([110 11 52 21],'w', orange,1.3,navy,fs-0.5,{'\textbf{Resistance sensing}','$R(\xi)=\rho_e(\xi)\,L_{\mathrm{wire}}/A_c$','measured at the same V/I terminals','(no added sensor)'});
draw_block([38 11 62 21], 'w', orange,1.3,navy,fs-0.5,{'\textbf{Self-sensing estimator}','$\hat{\xi}$: resistance inversion + low-pass filter','$\hat{T}$: Liang--Rogers inversion (in window),','dead-reckoning (outside window)'});

%% 3) Forward path
draw_arrow([24 58],[32 58],navy,1.4,'-');
draw_arrow([72 58],[80 58],navy,1.4,'-');
draw_arrow([106 58],[114 58],navy,1.4,'-');
draw_arrow([158 58],[168 58],navy,1.4,'-');
label(76,61.5,'$I_{\mathrm{ff}}$',navy,fs-1,'center');
label(173,58,{'Stroke','$s(t)$'},navy,fs-1,'center');

%% 4) Feedback path
draw_arrow([136 46],[136 32],orange,1.4,'-');
draw_arrow([110 21.5],[100 21.5],orange,1.4,'-');
draw_arrow([52 32],[52 46],orange,1.4,'-');
label(138.5,39,'$R_{\mathrm{meas}}$',orange,fs-1,'left');
label(54.5,39,'$\hat{T},\,\hat{\xi}$',orange,fs-1,'left');

%% 5) Oracle bypass, from the plant to the controller over the top
plot([150 150 62],[70 76 76],'--','Color',gray,'LineWidth',1.2);
draw_arrow([62 76],[62 70],gray,1.2,'--');
label(106,79.3,'Oracle reference (idealized): true $T,\,\xi$ fed directly to the controller, bypassing the estimator',gray,fs-1.5,'center');

%% 6) Legend
legend_entry(30, 9,  '-', navy,  1.6,'Feed-forward control path');
legend_entry(82, 9,  '-', orange,1.6,'Self-sensing feedback');
legend_entry(131,8.4,'--',gray,  1.3,'Oracle bypass');

    function legend_entry(x,len,style,color,lw,str)
        % Short line sample followed by its meaning
        plot([x x+len],[3.5 3.5],style,'Color',color,'LineWidth',lw);
        label(x+10.5,3.5,str,color,fs-1.5,'left');
    end
end

function draw_block(b,fill,edge,lw,color,fs,lines)
% Rounded block with centered lines of LaTeX text
rectangle('Position',b,'Curvature',[0.12 0.25],'FaceColor',fill,'EdgeColor',edge,'LineWidth',lw);
n = numel(lines);
for k = 1:n
    label(b(1)+b(3)/2, b(2)+b(4)/2+((n+1)/2-k)*4.4, lines{k}, color, fs, 'center');
end
end

function label(x,y,str,color,fs,align)
% LaTeX text with the chosen horizontal alignment
text(x,y,str,'Interpreter','latex','HorizontalAlignment',align,'VerticalAlignment','middle','Color',color,'FontSize',fs);
end

function draw_arrow(p,q,color,lw,style)
% Straight arrow from p to q with a filled head
u = (q-p)/norm(q-p); n = [-u(2) u(1)]; base = q-2.4*u;
plot([p(1) base(1)],[p(2) base(2)],style,'Color',color,'LineWidth',lw);
patch([q(1) base(1)+1.1*n(1) base(1)-1.1*n(1)],[q(2) base(2)+1.1*n(2) base(2)-1.1*n(2)],color,'EdgeColor',color);
end
