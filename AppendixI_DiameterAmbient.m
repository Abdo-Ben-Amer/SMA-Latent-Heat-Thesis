%% ============================================================
%  AppendixI_DiameterAmbient.m   (Appendix I of the thesis)
%  Sensitivity of the FF-LHC benefit to wire diameter, ambient temperature
%  and four more parameters, changed one at a time by -20% to +20%.
%
%  Compared runs (both with a PURE wire, no filler)
%    baseline : open-loop current ramp up to Iset, no control
%    FF-LHC   : feed-forward law with the latent-heat term
%
%  A percentage of a Celsius temperature has no physical meaning, so A_s, A_f
%  and Tamb are shifted additively: +-20% means +-2 degC for A_s and A_f (20%
%  of the 10 degC window) and +-5 degC for Tamb (20% of 25 degC).
%
%  Results : Figure I.1 and Tables I.1 and I.2.
%  Run     : type AppendixI_DiameterAmbient in MATLAB R2018a or later.
%            The figure is only displayed; nothing is saved to disk.
% ============================================================
clear; clc; close all;

%% 1) Baseline values (Table 4.1); current ceiling 0.7 A as in Appendices F and G
base = struct('d',150e-6,'Lwire',10e-3,'rho_m',6450,'cp',837,'h_conv',120,'Tamb',25,'L_lat',24000, ...
    'As_t',68,'Af_t',78,'rho_e_A',1.00e-6,'rho_e_M',0.80e-6,'epsilon',0.3,'sigma_SB',5.670374419e-8, ...
    'theat',10,'Ilimit',0.7);

%% 2) Swept parameters: field name, value that corresponds to 100%, label
sweep = {'L_lat',  base.L_lat,  'Latent heat L_{lat}'; ...
         'd',      base.d,      'Wire diameter d'; ...
         'Tamb',   25,          'Ambient temp. T_{amb}'; ...
         'h_conv', base.h_conv, 'Convection coeff. h_{conv}'; ...
         'As_t',   10,          'Austenite-start A_s'; ...
         'Af_t',   10,          'Austenite-finish A_f'};
pct = [-20 -10 0 10 20];                 % perturbations (%)
NP  = size(sweep,1);
red = zeros(NP,numel(pct));              % reduction of the time to A_f (%)

%% 3) Solve the 30 cases and print Table I.1
fprintf('%-8s %5s %10s %11s %11s %10s %9s %8s\n','param','pct','value','t_base (s)','t_FFLHC (s)','time red.%','energy %','Ipk (A)');
for i = 1:NP
    for k = 1:numel(pct)
        p = base;
        p.(sweep{i,1}) = base.(sweep{i,1}) + sweep{i,2}*pct(k)/100;
        o = run_scenario(p);
        red(i,k) = round(o.time_red,2);
        fprintf('%-8s %+4d%% %10.5g %11.2f %11.2f %10.1f %9.1f %8.3f\n', ...
            sweep{i,1}, pct(k), p.(sweep{i,1}), o.t_base, o.t_ff, o.time_red, o.energy_change, o.Ipk);
    end
end

%% 4) Tornado values, Table I.2: change of the benefit at -20% and +20% (points)
low   = red(:,1)   - red(:,3);
high  = red(:,end) - red(:,3);
swing = abs(high) + abs(low);
[~,ord] = sort(swing,'ascend');
fprintf('\n%-28s %8s %8s %8s\n','Parameter','-20%','+20%','total');
for i = flipud(ord).', fprintf('%-28s %8.2f %8.2f %8.2f\n', sweep{i,3}, low(i), high(i), swing(i)); end

%% 5) Figure I.1: curves of the six parameters (left) and tornado diagram (right)
figure('Color','w','Position',[100 100 1300 560]);
a1 = subplot(1,2,1); hold on;
markers = {'-o','-s','-^','-d','-v','-p'};
for i = 1:NP
    plot(pct,red(i,:),markers{i},'LineWidth',2,'MarkerSize',8,'MarkerFaceColor','w');
end
grid on; box on; set(a1,'FontSize',13); ylim([40 58]);
xlabel('Parameter perturbation from baseline (%)'); ylabel('Reduction in time-to-A_f, FF-LHC vs baseline (%)');
title('Sensitivity of FF-LHC time-reduction benefit','FontWeight','normal');
lg1 = legend(sweep(:,3),'Location','south'); lg1.NumColumns = 2; lg1.FontSize = 9;
a2 = subplot(1,2,2);
barh(1:NP,high(ord),'FaceColor',[0.1 0.3 0.7]); hold on;
barh(1:NP,low(ord),'FaceColor',[0.75 0.75 0.75]);
plot([0 0],[0.4 6.6],'k-','HandleVisibility','off');
set(a2,'YTick',1:NP,'YTickLabel',sweep(ord,3),'FontSize',13); ylim([0.4 7.4]); grid on; box on;
xlabel('Change in time-reduction benefit vs. baseline (pp)');
title('Tornado diagram (\pm20% perturbation)','FontWeight','normal');
lg2 = legend('+20% perturbation','-20% perturbation','Location','north','Orientation','horizontal'); lg2.FontSize = 11;
set(gcf,'Renderer','painters');

%% ============================================================
%  Local functions (constants are passed in the struct p)
% ============================================================
function out = run_scenario(p)
    % Recompute the derived quantities for this parameter set, then solve both runs
    Ac      = pi*(p.d/2)^2;                   % cross-sectional area (m^2)
    p.Asurf = pi*p.d*p.Lwire;                 % lateral surface area (m^2)
    p.m     = p.rho_m*Ac*p.Lwire;             % wire mass (kg)
    p.a_A   = pi/(p.Af_t - p.As_t);           % Liang-Rogers heating constant (1/degC)
    p.Tset  = p.Af_t + 12;                    % target temperature (degC)
    p.rate  = (p.Tset - p.Tamb)/p.theat;      % requested heating rate (degC/s)
    p.R     = @(xi) (p.rho_e_A + (p.rho_e_M - p.rho_e_A)*xi)*p.Lwire/Ac;   % resistance (ohm)
    Iset    = sqrt(heat_loss(p.Tset,p)/p.R(0));                            % holding current (A)
    [t_b,E_b]     = heat_wire(@(t,x) Iset*min(t/p.theat,1), p);
    [t_f,E_f,Ipk] = heat_wire(@(t,x) Iff_cmd(x(1),x(2),p), p);
    out = struct('t_base',t_b, 't_ff',t_f, 'time_red',100*(t_b-t_f)/t_b, 'energy_change',100*(E_f-E_b)/E_b, 'Ipk',Ipk);
end

function [t_Af,E,Ipk] = heat_wire(Icmd,p)
    % Heat the wire with the current law Icmd(t,x); time, energy and peak current up to A_f
    opts  = odeset('RelTol',1e-7,'AbsTol',1e-7,'MaxStep',0.02);
    [t,x] = ode45(@(t,x) wire_ode(x,Icmd(t,x),p), [0 60], [p.Tamb;1], opts);
    i = find(x(:,1) >= p.Af_t,1,'first');
    assert(~isempty(i),'The wire does not reach A_f within 60 s.');
    I = arrayfun(@(k) Icmd(t(k),x(k,:)),(1:i)');
    t_Af = t(i);  E = trapz(t(1:i), I.^2.*p.R(x(1:i,2)));  Ipk = max(I);
end

function dxdt = wire_ode(x,I,p)
    % Energy balance of the wire. State x = [T; xi].
    dTdt = (I^2*p.R(x(2)) - heat_loss(x(1),p))/Ceff_wire(x(1),p);
    dxdt = [dTdt; dxidT_heat(x(1),p)*dTdt];
end

function s = dxidT_heat(T,p)
    % Liang-Rogers heating branch, martensite -> austenite, zero outside A_s..A_f
    s = -0.5*p.a_A*sin(p.a_A*(T - p.As_t))*(T > p.As_t && T < p.Af_t);
end

function C = Ceff_wire(T,p)
    % Effective heat capacity including the latent heat (J/K)
    C = p.m*p.cp - p.m*p.L_lat*dxidT_heat(T,p);
end

function Q = heat_loss(T,p)
    % Convective and radiative losses to the ambient (W)
    Q = p.h_conv*p.Asurf*(T - p.Tamb) + p.epsilon*p.sigma_SB*p.Asurf*((T + 273.15)^4 - (p.Tamb + 273.15)^4);
end

function I = Iff_cmd(T,xi,p)
    % FF-LHC law, Equation (2.9). The rate drops to zero (hold) at Tset.
    I = min(sqrt(max(0,Ceff_wire(T,p)*p.rate*(T < p.Tset) + heat_loss(T,p))/p.R(xi)), p.Ilimit);
end
