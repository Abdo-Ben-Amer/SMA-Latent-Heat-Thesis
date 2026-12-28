function Figure2_1_Diagram()
%% ============================================================
%  Figure2_1_Diagram.m           (Figure 2.1 of the thesis)
%  Schematic of the transformation between martensite and austenite:
%  heating (top arrow, absorbs latent heat) and cooling (bottom arrow,
%  releases latent heat). It is a drawing; no simulation is run.
%
%  Run : type Figure2_1_Diagram in MATLAB R2018a or later.
%        The figure is only displayed; nothing is saved to disk.
% ============================================================

%% 1) Colors, font size and drawing area
navy = [0.09 0.14 0.24]; orange = [0.89 0.33 0.13]; blue = [0.16 0.50 0.66];
fs = 10;
figure('Color','w','Units','centimeters','Position',[2 2 15 5.6]);
axes('Position',[0 0 1 1]); hold on; axis([-2 152 0 56]); axis off;

%% 2) The two phases
phase_box(4,  'Martensite','(B19$^\prime$), $\xi = 1$');
phase_box(112,'Austenite', '(B2), $\xi = 0$');

%% 3) Heating arrow, left to right
draw_arrow([40 34],[110 34],orange);
label(75,43.5,'\textbf{Heating}',orange,fs+0.5);
label(75,38.2,'$\xi: 1 \rightarrow 0$, \ \ $A_s \rightarrow A_f$ \ (absorbs $L$)',orange,fs-0.5);

%% 4) Cooling arrow, right to left
draw_arrow([110 22],[40 22],blue);
label(75,17.6,'$\xi: 0 \rightarrow 1$, \ \ $M_s \rightarrow M_f$ \ (releases $L$)',blue,fs-0.5);
label(75,12.4,'\textbf{Cooling}',blue,fs+0.5);

    function phase_box(x,name,detail)
        % Rounded box with the name of the phase and its martensite fraction
        rectangle('Position',[x 18 34 20],'Curvature',[0.15 0.3],'FaceColor','w','EdgeColor',navy,'LineWidth',1.2);
        label(x+17,31.2,['\textbf{' name '}'],navy,fs+0.5);
        label(x+17,24.4,detail,navy,fs);
    end
end

function label(x,y,str,color,fs)
% Centered LaTeX text
text(x,y,str,'Interpreter','latex','HorizontalAlignment','center','VerticalAlignment','middle','Color',color,'FontSize',fs);
end

function draw_arrow(p,q,color)
% Straight arrow from p to q with a filled head
u = (q-p)/norm(q-p); n = [-u(2) u(1)]; base = q-3*u;
plot([p(1) base(1)],[p(2) base(2)],'-','Color',color,'LineWidth',1.8);
patch([q(1) base(1)+1.3*n(1) base(1)-1.3*n(1)],[q(2) base(2)+1.3*n(2) base(2)-1.3*n(2)],color,'EdgeColor',color);
end
