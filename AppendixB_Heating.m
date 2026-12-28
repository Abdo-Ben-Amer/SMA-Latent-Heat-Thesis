%% ============================================================
%  AppendixB_Heating.m           (Appendix B of the thesis, heating model)
%  HEATING comparison of two ways to reduce the effect of latent heat:
%
%  METHOD 1, non-transforming composite (material level, passive):
%    a volume fraction phi of the wire is replaced by a filler that does
%    not transform. Less active SMA mass means less latent heat, at the
%    cost of a smaller stroke. The drive is a simple open-loop ramp up to
%    Iset, the steady current that holds the austenitic wire at Tset.
%
%  METHOD 2, FF-LHC (control level, active):
%    the wire stays pure NiTi. The controller inverts the energy balance
%    at every instant and commands the current that keeps dT/dt constant
%    although Ceff rises during the transformation (Equation 2.9):
%      I = sqrt( (Ceff(T)*rate + Qloss + Qrad) / R(xi) ), 0 <= I <= Ilimit
%    T and xi are assumed to be known exactly (ORACLE controller). The
%    realistic, self-sensing version is AppendixD_SelfSensing.m.
%
%  ISOLATION CHECK: a pure wire under Method 1's ramp, which shows how much
%  of the gain of Method 1 comes from the material alone.
%
%  Assumptions: the filler does not change the electrical resistance; no
%  minor loops; no stress coupling; stroke proportional to (1 - xi).
%
%  Results : Figures 5.6 to 5.9 and Table 5.2.
%  Run     : type AppendixB_Heating in MATLAB R2018a or later.
%            Figures are only displayed; nothing is saved to disk.
% ============================================================
clear; clc; close all;

%% 1) Wire properties and geometry (Table 4.1)
d       = 150e-6;       % wire diameter (m)
Lwire   = 10e-3;        % modeled wire length (m)
rho_m   = 6450;         % SMA density (kg/m^3)
rho_e_A = 1.00e-6;      % austenite resistivity (ohm.m)
rho_e_M = 0.80e-6;      % martensite resistivity (ohm.m), Flexinol datasheet
eps_max = 0.04;         % maximum recoverable strain (4%)
p.cp       = 837;       % specific heat (J/kg.K)
p.h_conv   = 120;       % convection coefficient (W/m^2.K), assumed
p.Tamb     = 25;        % ambient temperature (degC)
p.L_lat    = 24000;     % latent heat of transformation (J/kg)
p.As_t     = 68;        % austenite start temperature A_s (degC)
p.Af_t     = 78;        % austenite finish temperature A_f (degC)
p.epsilon  = 0.3;       % surface emissivity (-), assumed
p.sigma_SB = 5.670374419e-8;             % Stefan-Boltzmann constant (W/m^2.K^4)
Ac      = pi*(d/2)^2;                    % cross-sectional area (m^2)
p.Asurf = pi*d*Lwire;                    % lateral surface area (m^2)
p.a_A   = pi/(p.Af_t - p.As_t);          % Liang-Rogers heating constant (1/degC)
p.R     = @(xi) (rho_e_A + (rho_e_M - rho_e_A)*xi)*Lwire/Ac;   % resistance (ohm)
m       = rho_m*Ac*Lwire;                % mass of the pure wire (kg)

%% 2) Method 1: composite wire (Table 4.2)
phi         = 0.15;     % filler volume fraction (15%), assumed
rho_filler  = 2260;     % filler density (kg/m^3), graphite
p.cp_filler = 710;      % filler specific heat (J/kg.K), graphite
m_SMA    = (1-phi)*rho_m*Ac*Lwire;       % active (transforming) mass (kg)
m_filler = phi*rho_filler*Ac*Lwire;      % inert mass, sensible heat only (kg)
fprintf('[Method 1] filler fraction phi = %.0f%%, m_SMA = %.3f mg, m_filler = %.3f mg (pure wire m = %.3f mg)\n', ...
    phi*100, m_SMA*1e6, m_filler*1e6, m*1e6);

%% 3) Drive design
theat    = 10;               % reference heating time (s)
Tbig     = 45;               % simulated time (s), long enough to reach steady state
p.Tset   = p.Af_t + 12;      % target temperature (degC), with margin above A_f
p.Ilimit = 0.4;              % current ceiling of Method 2 (A), datasheet level
p.rate   = (p.Tset - p.Tamb)/theat;      % heating rate requested by Method 2 (degC/s)
[Qloss_ss,Qrad_ss] = heat_losses(p.Tset,p);
Iset  = sqrt((Qloss_ss + Qrad_ss)/p.R(0));   % holding current of the austenitic wire (A)
Iramp = @(t) Iset*min(t/theat,1);            % Method 1: ramp, then hold
fprintf('[design] Iset (Method 1 ramp/hold current for Tset=%.1f degC) = %.4f A  (Ilimit for Method 2 = %.2f A)\n', p.Tset, Iset, p.Ilimit);

%% 4) Simulations: Method 1, Method 2 and the isolation check
opts = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.01);
x0   = [p.Tamb; 1];          % ambient temperature, fully martensite
[t_m1,x_m1]   = ode45(@(t,x) wire_ode(x,Iramp(t),m_SMA,m_filler,p),    [0 Tbig], x0, opts);
[t_m2,x_m2]   = ode45(@(t,x) wire_ode(x,Iff_cmd(x(1),x(2),m,p),m,0,p), [0 Tbig], x0, opts);
[t_iso,x_iso] = ode45(@(t,x) wire_ode(x,Iramp(t),m,0,p),               [0 Tbig], x0, opts);
I_m1 = Iramp(t_m1);
I_m2 = arrayfun(@(T,xi) Iff_cmd(T,xi,m,p), x_m2(:,1), x_m2(:,2));

%% 5) Stroke: linear in the austenite fraction, reduced by the filler
smax_m1   = eps_max*(1-phi)*Lwire*1e3;       % maximum stroke of the composite (mm)
smax_m2   = eps_max*Lwire*1e3;               % maximum stroke of the pure wire (mm)
stroke_m1 = smax_m1*(1 - x_m1(:,2));
stroke_m2 = smax_m2*(1 - x_m2(:,2));

%% 6) Quantitative summary (Table 5.2)
i1 = first_reach(x_m1(:,1) >= p.Af_t);       % first sample at or above A_f
i2 = first_reach(x_m2(:,1) >= p.Af_t);
i3 = first_reach(x_iso(:,1) >= p.Af_t);
t1 = t_m1(i1);  t2 = t_m2(i2);  t3 = t_iso(i3);
E1 = trapz(t_m1(1:i1), I_m1(1:i1).^2.*p.R(x_m1(1:i1,2)));    % Joule energy up to A_f (J)
E2 = trapz(t_m2(1:i2), I_m2(1:i2).^2.*p.R(x_m2(1:i2,2)));
fprintf('\n=== Appendix B, heating model: Method 1 (composite) vs Method 2 (FF-LHC) ===\n');
fprintf('Time to complete transformation (reach A_f=%.0f degC):\n', p.Af_t);
fprintf('  Method 1 (composite, simple ramp) : %.2f s\n', t1);
fprintf('  Method 2 (FF-LHC, active control)  : %.2f s\n', t2);
fprintf('  --> Method 2 is %.1f%% faster than Method 1 in this comparison\n', 100*(t1-t2)/t1);
fprintf('Electrical energy to complete transformation:\n');
fprintf('  Method 1 : %.2f mJ\n', E1*1e3);
fprintf('  Method 2 : %.2f mJ\n', E2*1e3);
fprintf('Peak current used: Method 1 = %.3f A (ramp/hold at Iset = %.2f A), Method 2 = %.3f A (Ilimit = %.2f A)\n', ...
    max(I_m1(1:i1)), Iset, max(I_m2(1:i2)), p.Ilimit);
fprintf('\n--- Isolation check: Method 1''s own material contribution (same Iset=%.3f A ramp) ---\n', Iset);
fprintf('  Diluted (Method 1 material) : %.2f s\n', t1);
fprintf('  Pure (undiluted) wire       : %.2f s\n', t3);
fprintf('  --> dilution-only speedup: %.1f%%\n', 100*(t3-t1)/t3);
fprintf('\nMechanical stroke 10-90%% rise time:\n');
fprintf('  Method 1 : %.3f s  (max stroke reduced to %.4f mm by dilution, vs %.4f mm full)\n', ...
    rise_time_1090(t_m1,stroke_m1,smax_m1), smax_m1, smax_m2);
fprintf('  Method 2 : %.3f s  (max stroke %.4f mm, unchanged)\n', rise_time_1090(t_m2,stroke_m2,smax_m2), smax_m2);

%% 7) Figure 5.6: temperature
c1 = [0.2 0.5 0.3];  c2 = [0.1 0.3 0.7];     % green = Method 1, blue = Method 2
new_figure(533);
plot(t_m1,x_m1(:,1),'--','Color',c1,'LineWidth',2); hold on;
plot(t_m2,x_m2(:,1),'-','Color',c2,'LineWidth',2);
xlim([0 20]);
plot(xlim,[p.As_t p.As_t],':k','HandleVisibility','off'); text(0,p.As_t,' A_s','VerticalAlignment','bottom');
plot(xlim,[p.Af_t p.Af_t],':k','HandleVisibility','off'); text(0,p.Af_t,' A_f','VerticalAlignment','bottom');
xlabel('Time t (s)'); ylabel('Temperature T (\circC)'); grid on;
legend('Method 1: non-transforming composite (simple ramp)','Method 2: FF-LHC (active control)','Location','southeast');

%% 8) Figure 5.7: current
new_figure(494);
plot(t_m1,I_m1,'--','Color',c1,'LineWidth',2); hold on;
plot(t_m2,I_m2,'-','Color',c2,'LineWidth',2);
xlim([0 20]); ylim([0 0.4]);
xlabel('Time t (s)'); ylabel('Current I (A)'); grid on;
legend('Method 1: non-transforming composite','Method 2: FF-LHC','Location','southeast');

%% 9) Figure 5.8: stroke
new_figure(589);
plot(t_m1,stroke_m1,'--','Color',c1,'LineWidth',2); hold on;
plot(t_m2,stroke_m2,'-','Color',c2,'LineWidth',2);
xlim([0 20]); ylim([0 0.5]);
xlabel('Time t (s)'); ylabel('Stroke (mm)'); grid on;
legend('Method 1: non-transforming composite (reduced max stroke)','Method 2: FF-LHC (full stroke)','Location','northwest');

%% 10) Figure 5.9: why Method 1 helps, a lower peak of the effective heat capacity
Tq = linspace(p.As_t,p.Af_t,400);
new_figure(507);
plot(Tq,Ceff_wire(Tq,m,0,p)*1e3,'-','Color',[0.00 0.30 0.85],'LineWidth',2); hold on;
plot(Tq,Ceff_wire(Tq,m_SMA,m_filler,p)*1e3,'-','Color',[0.90 0.45 0.00],'LineWidth',2);
xlabel('Temperature T (\circC)'); ylabel('Effective heat capacity C_{eff} (mJ/K)'); grid on;
legend('Pure NiTi wire','Composite (Method 1, \phi = 15% filler)','Location','south');

%% ============================================================
%  Local functions (constants are passed in the struct p)
% ============================================================
function s = dxidT_heat(T,p)
    % Liang-Rogers heating branch, martensite -> austenite, zero outside A_s..A_f
    s = -0.5*p.a_A*sin(p.a_A*(T - p.As_t)).*(T > p.As_t & T < p.Af_t);
end

function [Qloss,Qrad] = heat_losses(T,p)
    % Convective and radiative losses to the ambient (W)
    Qloss = p.h_conv*p.Asurf*(T - p.Tamb);
    Qrad  = p.epsilon*p.sigma_SB*p.Asurf*((T + 273.15)^4 - (p.Tamb + 273.15)^4);
end

function C = Ceff_wire(T,m_act,m_fil,p)
    % Effective heat capacity (J/K): only the active mass m_act carries latent
    % heat, the filler mass m_fil adds sensible heat. Pure wire: m_fil = 0.
    C = m_act*p.cp - m_act*p.L_lat*dxidT_heat(T,p) + m_fil*p.cp_filler;
end

function dxdt = wire_ode(x,I,m_act,m_fil,p)
    % Energy balance of the wire. State x = [T; xi].
    [Qloss,Qrad] = heat_losses(x(1),p);
    dTdt = (I^2*p.R(x(2)) - Qloss - Qrad)/Ceff_wire(x(1),m_act,m_fil,p);
    dxdt = [dTdt; dxidT_heat(x(1),p)*dTdt];
end

function I = Iff_cmd(T,xi,m,p)
    % Method 2, Equation (2.9): current that gives the requested heating rate at
    % the present Ceff. The rate drops to zero (hold) once Tset is reached.
    [Qloss,Qrad] = heat_losses(T,p);
    Qgen_req = Ceff_wire(T,m,0,p)*p.rate*(T < p.Tset) + Qloss + Qrad;
    I = min(sqrt(max(0,Qgen_req)/p.R(xi)), p.Ilimit);
end

function i = first_reach(cond)
    % Index of the first sample that meets the condition
    i = find(cond,1,'first');
    assert(~isempty(i),'The wire never completes the transformation: increase Tbig.');
end

function rt = rise_time_1090(t,stroke,smax)
    % Time between 10% and 90% of the maximum stroke (s)
    rt = t(first_reach(stroke >= 0.9*smax)) - t(first_reach(stroke >= 0.1*smax));
end

function new_figure(height)
    % Common figure width and font of the thesis figures
    figure('Color','w','Position',[100 100 900 height],'DefaultAxesFontSize',13);
end
