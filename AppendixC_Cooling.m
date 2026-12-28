%% ============================================================
%  AppendixC_Cooling.m           (Appendix C of the thesis, cooling model)
%  COOLING comparison of the same two methods as AppendixB_Heating.m.
%  The run starts hot and fully austenitic (T = Tset, xi = 0), the state
%  reached at the end of heating, and follows the wire down to M_f.
%
%  METHOD 1, non-transforming composite (passive):
%    the same composite wire cools naturally with I = 0. It releases less
%    latent heat, so it leaves the M_s..M_f window sooner, with no extra
%    energy.
%
%  METHOD 2, active feed-forward cooling (pure wire):
%    no current can cool the wire, so a small auxiliary actuator (micro-fan
%    or thermoelectric module, assumed) removes an extra power Qactive. It is
%    found by inverting the energy balance for a constant cooling rate:
%      Qactive = -Ceff(T)*rate - Qloss - Qrad, 0 <= Qactive <= Qactive_max
%    T and xi are assumed to be known exactly (oracle).
%
%  COOLING-TARGET SWEEP: Method 2 is solved for five target times. The 10 s
%  target is the Method 2 case of Table 5.3; all five give Figure 5.14, the
%  trade-off between cooling time and auxiliary energy.
%
%  Note: the reported energy is the heat removed from the wire, not the
%  electrical consumption of the cooling actuator.
%
%  Results : Figures 5.10 to 5.14 and Table 5.3.
%  Run     : type AppendixC_Cooling in MATLAB R2018a or later.
%            Figures are only displayed; nothing is saved to disk.
% ============================================================
clear; clc; close all;

%% 1) Wire properties and geometry (Table 4.1), same wire as Appendix B
d       = 150e-6;       % wire diameter (m)
Lwire   = 10e-3;        % modeled wire length (m)
rho_m   = 6450;         % SMA density (kg/m^3)
eps_max = 0.04;         % maximum recoverable strain (4%)
p.cp       = 837;       % specific heat (J/kg.K)
p.h_conv   = 120;       % convection coefficient (W/m^2.K), assumed
p.Tamb     = 25;        % ambient temperature (degC)
p.L_lat    = 24000;     % latent heat of transformation (J/kg)
p.Ms_t     = 52;        % martensite start temperature M_s (degC)
p.Mf_t     = 42;        % martensite finish temperature M_f (degC)
p.xi0      = 0;         % martensite fraction at the start of cooling (austenite)
p.epsilon  = 0.3;       % surface emissivity (-), assumed
p.sigma_SB = 5.670374419e-8;             % Stefan-Boltzmann constant (W/m^2.K^4)
Ac      = pi*(d/2)^2;                    % cross-sectional area (m^2)
p.Asurf = pi*d*Lwire;                    % lateral surface area (m^2)
p.a_M   = pi/(p.Ms_t - p.Mf_t);          % Liang-Rogers cooling constant (1/degC)
m       = rho_m*Ac*Lwire;                % mass of the pure wire (kg)

%% 2) Method 1: composite wire (Table 4.2), same as Appendix B
phi         = 0.15;     % filler volume fraction (15%), assumed
rho_filler  = 2260;     % filler density (kg/m^3), graphite
p.cp_filler = 710;      % filler specific heat (J/kg.K), graphite
m_SMA    = (1-phi)*rho_m*Ac*Lwire;       % active (transforming) mass (kg)
m_filler = phi*rho_filler*Ac*Lwire;      % inert mass, sensible heat only (kg)

%% 3) Cooling design
Tset       = 78 + 12;            % start temperature (degC), A_f + 12 as in Appendix B
Tcool_span = 60;                 % simulated time (s), long enough to reach ambient
targets    = [10 5 3 2 1];       % target times from Tset to M_f (s), first = Table 5.3
Qloss_Tset = heat_losses(Tset,p);            % convective loss at Tset (W)
p.Qactive_max = 5*Qloss_Tset;                % ceiling of the cooling actuator (W), assumed
rate = (p.Mf_t - Tset)./targets;             % requested cooling rates (degC/s, negative)
fprintf('[design] Tset = %.1f degC (start of cooling), target cooling rate = %.3f degC/s\n', Tset, rate(1));
fprintf('[design] Natural convective loss at Tset = %.2f mW, Q_active_max (assumed) = %.2f mW\n', ...
    Qloss_Tset*1e3, p.Qactive_max*1e3);

%% 4) Method 1 and isolation check: natural cooling, no actuator
opts = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.02);
x0   = [Tset; p.xi0];
[t_m1,x_m1]   = ode45(@(t,x) wire_ode(x,0,m_SMA,m_filler,p), [0 Tcool_span], x0, opts);
[t_iso,x_iso] = ode45(@(t,x) wire_ode(x,0,m,0,p),            [0 Tcool_span], x0, opts);
t1 = t_m1(first_reach(x_m1(:,1) <= p.Mf_t));       % time to M_f, composite (s)
t3 = t_iso(first_reach(x_iso(:,1) <= p.Mf_t));     % time to M_f, pure wire (s)

%% 5) Method 2 for each target time
n = numel(targets);
t_Mf = zeros(1,n);  E_aux = zeros(1,n);  Q_pk = zeros(1,n);
for j = 1:n
    [t,x] = ode45(@(t,x) wire_ode(x,Qactive_cmd(x(1),rate(j),m,p),m,0,p), [0 Tcool_span], x0, opts);
    Q = arrayfun(@(T) Qactive_cmd(T,rate(j),m,p), x(:,1));
    i = first_reach(x(:,1) <= p.Mf_t);
    t_Mf(j)  = t(i);                         % time to M_f (s)
    E_aux(j) = trapz(t(1:i), Q(1:i));        % heat removed by the actuator (J)
    Q_pk(j)  = max(Q(1:i));                  % peak cooling power (W)
    if j == 1, t_m2 = t; x_m2 = x; Q_m2 = Q; end     % keep the Table 5.3 case
end

%% 6) Stroke: returns to zero as the wire becomes martensitic again
smax_m1   = eps_max*(1-phi)*Lwire*1e3;       % maximum stroke of the composite (mm)
smax_m2   = eps_max*Lwire*1e3;               % maximum stroke of the pure wire (mm)
stroke_m1 = smax_m1*(1 - x_m1(:,2));
stroke_m2 = smax_m2*(1 - x_m2(:,2));

%% 7) Quantitative summary (Table 5.3 and the sweep of Section 5.3)
fprintf('\n=== Appendix C, cooling model: Method 1 (composite) vs Method 2 (active FF cooling) ===\n');
fprintf('Time to complete reverse transformation (reach M_f=%.0f degC):\n', p.Mf_t);
fprintf('  Method 1 (composite, passive)      : %.2f s\n', t1);
fprintf('  Method 2 (active FF cooling boost)  : %.2f s\n', t_Mf(1));
fprintf('  --> Method 2 is %.1f%% faster than Method 1 in this comparison\n', 100*(t1-t_Mf(1))/t1);
fprintf('Auxiliary cooling energy used:\n');
fprintf('  Method 1 : 0.00 mJ (fully passive, no actuator)\n');
fprintf('  Method 2 : %.2f mJ\n', E_aux(1)*1e3);
fprintf('Peak active cooling power used by Method 2: %.2f mW (ceiling %.2f mW)\n', Q_pk(1)*1e3, p.Qactive_max*1e3);
fprintf('\n--- Isolation check: Method 1''s own material contribution (both wires passive) ---\n');
fprintf('  Diluted (Method 1 material) : %.2f s\n', t1);
fprintf('  Pure (undiluted) wire       : %.2f s\n', t3);
fprintf('  --> dilution-only speedup: %.1f%%\n', 100*(t3-t1)/t3);
fprintf('\nMechanical stroke 90-10%% fall time (return toward rest position):\n');
fprintf('  Method 1 : %.3f s\n', fall_time_9010(t_m1,stroke_m1,smax_m1));
fprintf('  Method 2 : %.3f s\n', fall_time_9010(t_m2,stroke_m2,smax_m2));
fprintf('\n--- Cooling-target sweep of Method 2 (Figure 5.14) ---\n');
fprintf(' target(s)  t_Mf(s)  faster than M1(%%)  E_aux(mJ)  peak Q(mW)\n');
fprintf('  %5.0f    %6.2f      %6.1f          %6.2f     %7.1f\n', ...
    [targets; t_Mf; 100*(t1-t_Mf)/t1; E_aux*1e3; Q_pk*1e3]);

%% 8) Figure 5.10: temperature
c1 = [0.2 0.5 0.3];  c2 = [0.1 0.3 0.7];     % green = Method 1, blue = Method 2
new_figure(507);
plot(t_m1,x_m1(:,1),'--','Color',c1,'LineWidth',2); hold on;
plot(t_m2,x_m2(:,1),'-','Color',c2,'LineWidth',2);
xlim([0 10]);
plot(xlim,[p.Ms_t p.Ms_t],':k','HandleVisibility','off'); text(0,p.Ms_t,' M_s','VerticalAlignment','bottom');
plot(xlim,[p.Mf_t p.Mf_t],':k','HandleVisibility','off'); text(0,p.Mf_t,' M_f','VerticalAlignment','bottom');
xlabel('Time t (s)'); ylabel('Temperature T (\circC)'); grid on;
legend('Method 1: non-transforming composite (passive)','Method 2: active FF cooling (oracle)','Location','northeast');

%% 9) Figure 5.11: auxiliary cooling power
new_figure(507);
plot(t_m2,Q_m2*1e3,'-','Color',c2,'LineWidth',2); hold on;
xlim([0 10]);
plot(xlim,[0 0],'--','Color',c1,'LineWidth',2);
xlabel('Time t (s)'); ylabel('Active cooling power Q_{active} (mW)'); grid on;
legend('Method 2: active FF cooling boost','Method 1: passive (0 mW)','Location','northeast');

%% 10) Figure 5.12: stroke
new_figure(589);
plot(t_m1,stroke_m1,'--','Color',c1,'LineWidth',2); hold on;
plot(t_m2,stroke_m2,'-','Color',c2,'LineWidth',2);
xlim([0 10]); ylim([0 0.45]);
xlabel('Time t (s)'); ylabel('Stroke (mm)'); grid on;
legend('Method 1: non-transforming composite','Method 2: active FF cooling boost','Location','northeast');

%% 11) Figure 5.13: effective heat capacity on the cooling branch
Tq = linspace(p.Mf_t,p.Ms_t,400);
new_figure(507);
plot(Tq,Ceff_wire(Tq,m,0,p)*1e3,'-','Color',[0.00 0.30 0.85],'LineWidth',2); hold on;
plot(Tq,Ceff_wire(Tq,m_SMA,m_filler,p)*1e3,'-','Color',[0.90 0.45 0.00],'LineWidth',2);
xlabel('Temperature T (\circC)'); ylabel('Effective heat capacity C_{eff} (mJ/K)'); grid on;
legend('Pure NiTi wire','Composite (Method 1, \phi = 15% filler)','Location','south');

%% 12) Figure 5.14: cooling time against auxiliary energy
c3 = [0.85 0.33 0.10];
new_figure(507);
plot(E_aux*1e3,t_Mf,'-o','Color',c2,'LineWidth',2,'MarkerFaceColor',c2,'MarkerSize',8); hold on;
plot(0,t1,'s','Color',c1,'MarkerFaceColor',c1,'MarkerSize',10);
plot(0,t3,'d','Color',c3,'MarkerFaceColor',c3,'MarkerSize',10);
for j = 1:n
    text(E_aux(j)*1e3 + 1.0, t_Mf(j) + 0.08, sprintf('t_{cool,target} = %g s',targets(j)), 'FontSize',12);
end
xlim([-2 ceil(max(E_aux*1e3)/10)*10 + 12]);
yl = ylim; ylim([0 max(yl(2), t3 + 0.5)]);
xlabel('Auxiliary cooling energy E_{aux} (mJ)'); ylabel('Time to M_f (s)'); grid on;
legend('Method 2: active FF cooling (target sweep)','Method 1: composite, passive','Pure wire, passive','Location','northeast');
set(gcf,'Renderer','painters');

%% ============================================================
%  Local functions (constants are passed in the struct p)
% ============================================================
function s = dxidT_cool(T,p)
    % Liang-Rogers cooling branch, austenite -> martensite, zero outside M_f..M_s
    s = -(1-p.xi0)/2*p.a_M*sin(p.a_M*(T - p.Mf_t)).*(T > p.Mf_t & T < p.Ms_t);
end

function [Qloss,Qrad] = heat_losses(T,p)
    % Convective and radiative losses to the ambient (W)
    Qloss = p.h_conv*p.Asurf*(T - p.Tamb);
    Qrad  = p.epsilon*p.sigma_SB*p.Asurf*((T + 273.15)^4 - (p.Tamb + 273.15)^4);
end

function C = Ceff_wire(T,m_act,m_fil,p)
    % Effective heat capacity (J/K): only the active mass m_act carries latent
    % heat, the filler mass m_fil adds sensible heat. Pure wire: m_fil = 0.
    C = m_act*p.cp - m_act*p.L_lat*dxidT_cool(T,p) + m_fil*p.cp_filler;
end

function dxdt = wire_ode(x,Qactive,m_act,m_fil,p)
    % Energy balance with the current off. State x = [T; xi].
    [Qloss,Qrad] = heat_losses(x(1),p);
    dTdt = (0 - Qloss - Qrad - Qactive)/Ceff_wire(x(1),m_act,m_fil,p);
    dxdt = [dTdt; dxidT_cool(x(1),p)*dTdt];
end

function Qactive = Qactive_cmd(T,rate,m,p)
    % Method 2: extra cooling power that gives the requested rate at the present
    % Ceff. The actuator stops requesting a rate once M_f is reached.
    [Qloss,Qrad] = heat_losses(T,p);
    Qactive = min(max(-Ceff_wire(T,m,0,p)*rate*(T > p.Mf_t) - Qloss - Qrad,0), p.Qactive_max);
end

function i = first_reach(cond)
    % Index of the first sample that meets the condition
    i = find(cond,1,'first');
    assert(~isempty(i),'The wire never completes the transformation: increase Tcool_span.');
end

function ft = fall_time_9010(t,stroke,smax)
    % Time between 90% and 10% of the maximum stroke (s)
    ft = t(first_reach(stroke <= 0.1*smax)) - t(first_reach(stroke <= 0.9*smax));
end

function new_figure(height)
    % Common figure width and font of the thesis figures
    figure('Color','w','Position',[100 100 900 height],'DefaultAxesFontSize',13);
end
