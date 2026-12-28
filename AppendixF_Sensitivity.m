function AppendixF_Sensitivity()
%% ============================================================
%  AppendixF_Sensitivity.m       (Appendix F of the thesis)
%  One-at-a-time sensitivity of the heating comparison (Section 6.6).
%  Six parameters are changed one by one while all the others keep their
%  baseline values (Tables 4.1 and 4.2). For every value the file solves
%    - Method 1 : composite wire, current ramp up to Iset
%    - Method 2 : FF-LHC, feed-forward with the latent-heat term
%    - the same feed-forward controller WITHOUT the latent-heat term
%  and prints: peak Ceff/cp, speedup of Method 2 over Method 1, energy and
%  peak current of Method 2, and the time and energy gain that come from
%  the latent-heat term alone.
%
%  The current ceiling is 0.7 A here (0.4 A in Appendix B), so that the
%  ceiling does not hide the effect of the parameters.
%
%  Results : Figure 6.2 and Table 6.2.
%  Run     : type AppendixF_Sensitivity in MATLAB R2018a or later.
%            The figure is only displayed; nothing is saved to disk.
% ============================================================

%% 1) Baseline values
base = struct('d',150e-6,'Lwire',10e-3,'rho_m',6450,'cp',837,'rho_e_A',1.00e-6,'rho_e_M',0.80e-6, ...
    'h_conv',120,'Tamb',25,'L_lat',24000,'As_t',68,'Af_t',78,'epsilon',0.3,'phi',0.15, ...
    'rho_filler',2260,'cp_filler',710,'theat',10.0,'Ilimit',0.7);

%% 2) Swept parameters: field name, values, tick labels, panel title
sweep = { ...
    'h_conv',            [80 120 160 200 250],  {'80','120','160','200','250'}, 'Convection coeff. h (W/(m^2 K))'; ...
    'L_lat',             [18000 24000 30000],   {'18','24','30'},               'Latent heat L (kJ/kg)'; ...
    'window_width',      [8 10 12],             {'8','10','12'},                'Window width A_f - A_s (\circC)'; ...
    'phi',               [0.05 0.10 0.15 0.20], {'5%','10%','15%','20%'},       'Filler fraction \phi'; ...
    'resistivity_scale', [0.8 1.0 1.2],         {'-20%','baseline','+20%'},     'Resistivity scale'; ...
    'rho_ratio',         [0.70 0.80 0.90],      {'0.70','0.80','0.90'},         'Resistivity ratio \rho_M/\rho_A'};

%% 3) Solve every case and print Table 6.2
n = size(sweep,1);
res = cell(1,n);          % columns: Ceff/cp, speedup, energy, peak current, latent gain in time, in energy
fprintf('\n%-18s %-12s %8s %8s %10s %8s %8s %8s\n','Parameter','Value','Ceff/cp','M2 sp%','E_M2 mJ','Ipk A','Lat %','LatE %');
fprintf('%s\n',repmat('-',1,88));
for k = 1:n
    for j = 1:numel(sweep{k,2})
        v = sweep{k,2}(j);
        p = base;
        switch sweep{k,1}
            case 'window_width'           % A_s stays fixed, A_f moves
                p.Af_t = p.As_t + v;
            case 'resistivity_scale'      % both phases scaled together
                p.rho_e_A = base.rho_e_A*v; p.rho_e_M = base.rho_e_M*v;
            case 'rho_ratio'              % martensite resistivity only
                p.rho_e_M = base.rho_e_A*v;
            otherwise
                p.(sweep{k,1}) = v;
        end
        res{k}(j,:) = run_case(p);
        fprintf('%-18s %-12s %8.2f %8.1f %10.1f %8.3f %8.1f %8.1f\n',sweep{k,1},sweep{k,3}{j},res{k}(j,:));
    end
end

%% 4) Figure 6.2: bars = peak Ceff/cp (left axis), markers = speedups (right axis)
orange = [0.8 0.35 0.15];  green = [0.15 0.55 0.35];
figure('Color','w','Position',[50 50 760 690],'MenuBar','none','ToolBar','none');
for k = 1:n
    R = res{k}; x = 1:size(R,1);
    col = mod(k-1,2); row = floor((k-1)/2);
    pos = [0.08+col*0.455 0.695-row*0.315 0.385 0.215];
    ax = axes('Position',pos);
    bar(ax,x,R(:,1),0.6,'FaceColor',[0.55 0.65 0.8],'EdgeColor','none'); hold(ax,'on');
    set(ax,'XTick',x,'XTickLabel',sweep{k,3},'FontSize',10,'YLim',[0 16],'YTick',[0 2 4 6 8],'XLim',[0.4 numel(x)+0.6],'Box','off');
    title(ax,sweep{k,4},'FontSize',10.5);
    ax2 = axes('Position',pos,'Color','none','YAxisLocation','right','XLim',get(ax,'XLim'),'XTick',[],'XColor','none','YLim',[-30 82],'YTick',[20 40 60 80],'FontSize',10);
    hold(ax2,'on');
    h1 = plot(ax2,x,R(:,2),'o-','Color',orange,'LineWidth',1.6,'MarkerSize',5,'MarkerFaceColor',orange);
    h2 = plot(ax2,x,R(:,5),'s--','Color',green,'LineWidth',1.6,'MarkerSize',5,'MarkerFaceColor',green);
    for i = x
        value_label(ax,i,R(i,1)-0.3,sprintf('%.2f',R(i,1)),'top',[0.1 0.15 0.35]);
        value_label(ax2,i,R(i,2)+5,[num2str(round(R(i,2),1)) '%'],'bottom',[0.7 0.25 0.1]);
        value_label(ax2,i,R(i,5)-4.5,[num2str(round(R(i,5),1)) '%'],'top',[0.1 0.45 0.25]);
    end
    if col == 0, set(ax2,'YTickLabel',{}); end
    if k == 3, ylabel(ax,'Peak C_{eff}/(m c_p)  (bars)','FontSize',10.5); end
    if k == 4, ylabel(ax2,'Method-2 heating speedup, %  (markers)','FontSize',10.5); end
    if k == 2
        lg = legend(ax2,[h1 h2],{'vs. Method 1 (%)','vs. FF without latent term (%)'},'Orientation','horizontal','FontSize',10);
        set(lg,'Box','off','Position',[0.2 0.96 0.6 0.03]);
        set(ax2,'Position',pos);
    end
end
set(gcf,'Renderer','painters');
end

function out = run_case(p)
% Solve the three heating runs for one parameter set and return the six results
Ac = pi*(p.d/2)^2; Asurf = pi*p.d*p.Lwire; m = p.rho_m*Ac*p.Lwire;                  % geometry and mass
m_SMA = (1-p.phi)*m; m_filler = p.phi*p.rho_filler*Ac*p.Lwire;                      % composite masses
a_A = pi/(p.Af_t-p.As_t); Tset = p.Af_t + 12;                                       % window constant, target
slope = @(T) (T > p.As_t & T < p.Af_t).*(-0.5*a_A*sin(a_A*(T-p.As_t)));             % dxi/dT, heating branch
loss  = @(T) p.h_conv*Asurf*(T-p.Tamb) + p.epsilon*5.670374419e-8*Asurf*((T+273.15).^4-(p.Tamb+273.15)^4);
Rw    = @(xi) (p.rho_e_A + (p.rho_e_M-p.rho_e_A)*xi)*p.Lwire/Ac;                    % resistance (ohm)
Cpure = @(T) m*p.cp - m*p.L_lat*slope(T);                                           % pure wire (J/K)
Ccomp = @(T) m_SMA*p.cp - m_SMA*p.L_lat*slope(T) + m_filler*p.cp_filler;            % composite (J/K)
Iset  = sqrt(loss(Tset)/Rw(0));                                                     % holding current (A)
rate  = @(T) (Tset-p.Tamb)/p.theat*(T < Tset);                                      % requested rate (degC/s)
Iff   = @(x,C) min(sqrt(max(0,C*rate(x(1)) + loss(x(1)))/Rw(x(2))),p.Ilimit);       % feed-forward law
m1 = heat_wire(@(t,x) Iset*min(t/p.theat,1), Ccomp, loss, slope, Rw, p);            % Method 1
m2 = heat_wire(@(t,x) Iff(x,Cpure(x(1))),    Cpure, loss, slope, Rw, p);            % Method 2
nl = heat_wire(@(t,x) Iff(x,m*p.cp),         Cpure, loss, slope, Rw, p);            % without latent term
ratio = max(Cpure(linspace(p.As_t,p.Af_t,400)))/(m*p.cp);                           % peak Ceff/(m cp)
out = [ratio, 100*(1-m2.t/m1.t), m2.E, m2.Ipk, 100*(1-m2.t/nl.t), 100*(1-m2.E/nl.E)];
end

function r = heat_wire(Icmd,Ceff,loss,slope,Rw,p)
% Heat the wire with the current law Icmd(t,x); time (s), energy (mJ) and peak current up to A_f
rhs = @(t,x) [1; slope(x(1))]*(Icmd(t,x)^2*Rw(x(2)) - loss(x(1)))/Ceff(x(1));
[t,x] = ode45(rhs,[0 45],[p.Tamb;1],odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.01));
i = find(x(:,1) >= p.Af_t,1,'first');
I = arrayfun(@(k) Icmd(t(k),x(k,:)),(1:i)');
r = struct('t',t(i),'E',1e3*trapz(t(1:i),I.^2.*Rw(x(1:i,2))),'Ipk',max(I));
end

function value_label(ax,x,y,str,valign,color)
% Number written above or below a bar or marker
text(x,y,str,'Parent',ax,'HorizontalAlignment','center','VerticalAlignment',valign,'FontSize',10,'Color',color);
end
