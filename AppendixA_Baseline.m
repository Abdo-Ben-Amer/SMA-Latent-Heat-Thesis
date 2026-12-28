%% ============================================================
%  AppendixA_Baseline.m          (Appendix A of the thesis, baseline model)
%  Lumped thermo-electrical model of a NiTi (Flexinol) SMA wire with
%  latent heat: PROBLEM STATEMENT, no mitigation strategy applied.
%
%  What this file does
%    1) Heats the wire with a linear current ramp (0 -> Imax in theat).
%    2) Switches the current off and lets the wire cool naturally.
%    3) Repeats the cycle with a slow triangular current to draw the
%       closed current-temperature hysteresis loop.
%    4) Prints the numbers of Table 5.1.
%
%  Governing equations (Chapter 2)
%    m*Ceff(T)*dT/dt = I^2*R(xi) - Qloss - Qrad      energy balance
%    Ceff(T) = cp - L*dxi/dT                         latent heat term
%    R(xi)   = rho_e(xi)*Lwire/Ac                    phase resistivity
%    xi      = martensite fraction (1 = martensite, 0 = austenite)
%
%  Results : Figures 5.1 to 5.5 and Table 5.1.
%  Run     : type AppendixA_Baseline in MATLAB R2018a or later.
%            Figures are only displayed; nothing is saved to disk.
% ============================================================
clear; clc; close all;

%% 1) Wire properties and geometry (Table 4.1)
d       = 150e-6;       % wire diameter (m)
Lwire   = 10e-3;        % modeled wire length (m)
rho_e_A = 1.00e-6;      % austenite resistivity (ohm.m)
rho_e_M = 0.80e-6;      % martensite resistivity (ohm.m), Flexinol datasheet
p.cp       = 837;       % specific heat (J/kg.K)
p.h_conv   = 120;       % convection coefficient (W/m^2.K), assumed
p.Tamb     = 25;        % ambient temperature (degC)
p.L_lat    = 24000;     % latent heat of transformation (J/kg)
p.As_t     = 68;        % austenite start temperature A_s (degC)
p.Af_t     = 78;        % austenite finish temperature A_f (degC)
p.Ms_t     = 52;        % martensite start temperature M_s (degC)
p.Mf_t     = 42;        % martensite finish temperature M_f (degC)
p.epsilon  = 0.3;       % surface emissivity (-), assumed
p.sigma_SB = 5.670374419e-8;             % Stefan-Boltzmann constant (W/m^2.K^4)
Ac      = pi*(d/2)^2;                    % cross-sectional area (m^2)
p.Asurf = pi*d*Lwire;                    % lateral surface area (m^2)
p.m     = 6450*Ac*Lwire;                 % wire mass (kg), density 6450 kg/m^3
p.a_A   = pi/(p.Af_t - p.As_t);          % Liang-Rogers heating constant (1/degC)
p.a_M   = pi/(p.Ms_t - p.Mf_t);          % Liang-Rogers cooling constant (1/degC)
p.R     = @(xi) (rho_e_A + (rho_e_M - rho_e_A)*xi)*Lwire/Ac;   % resistance (ohm)

%% 2) Duty cycle
theat      = 10;        % duration of the heating ramp (s)
Imax       = 0.4;       % current at the end of the ramp (A)
Tcool_span = 60;        % cooling time observed after switch-off (s)
Ifun = @(t) Imax*(t/theat);

%% 3) Phase 1, HEATING: starts at Tamb, fully martensite (xi = 1)
opts = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',theat/2000);
[t_h,x_h] = ode45(@(t,x) wire_ode(x,Ifun(t),dxidT_heat(x(1),p),p), [0 theat], [p.Tamb; 1], opts);
T_h = x_h(:,1);
I_h = Ifun(t_h);

%% 4) Phase 2, COOLING: current off, starts from the final heating state
xiA0 = x_h(end,2);      % martensite fraction left at the end of heating (about 0)
opts = odeset(opts,'MaxStep',0.05);
[t_c,x_c] = ode45(@(t,x) wire_ode(x,0,dxidT_cool(x(1),xiA0,p),p), [0 Tcool_span], x_h(end,:).', opts);

% Join both phases into one continuous record
t_full  = [t_h; t_h(end) + t_c];
T_full  = [T_h; x_c(:,1)];
xi_full = [x_h(:,2); x_c(:,2)];
I_full  = [I_h; zeros(size(t_c))];
in_heat = (t_full <= theat) & (T_full >= p.As_t) & (T_full <= p.Af_t);   % heating plateau
in_cool = (t_full >  theat) & (T_full >= p.Mf_t) & (T_full <= p.Ms_t);   % cooling plateau

%% 5) Figures 5.1 and 5.2: heating phase against current and against time
plot_heating(I_h, T_h, 'Current I (A)', p);
plot_heating(t_h, T_h, 'Time t (s)', p);

%% 6) Figure 5.3: full duty cycle with both latent-heat plateaus
new_figure();
plot(t_full,T_full,'b-','LineWidth',2); hold on;
plot(t_full(in_heat),T_full(in_heat),'r-','LineWidth',3);
plot(t_full(in_cool),T_full(in_cool),'k-','LineWidth',3);
xlim([0 20]); ylim([20 160]);
plot([theat theat],ylim,':k','LineWidth',1,'HandleVisibility','off');
text(theat,130,' switch-off','VerticalAlignment','middle');
mark_levels([p.As_t p.Af_t p.Ms_t p.Mf_t],{' A_s',' A_f',' M_s',' M_f'});
xlabel('Time t (s)'); ylabel('Temperature T (\circC)'); grid on;
legend('Normal Joule heating / natural cooling','Heating transformation zone (latent heat absorbed)',...
       'Cooling transformation zone (latent heat released)','Location','northeast');

%% 7) Figure 5.4: martensite fraction over the same duty cycle
new_figure();
plot(t_full,xi_full,'b-','LineWidth',2); hold on;
xlim([0 20]); ylim([-0.05 1.05]);
plot([theat theat],ylim,':k','LineWidth',1,'HandleVisibility','off');
text(theat,1.05,' switch-off','VerticalAlignment','top');
xlabel('Time t (s)'); ylabel('Martensite fraction \xi (-)'); grid on;

%% 8) Figure 5.5: closed hysteresis loop with a slow triangular current
%  The current must come back down gradually to close the loop, so this is
%  a separate run: ramp up, ramp down, then a short hold at I = 0.
t_loop = 30;            % duration of each ramp (s), slow enough to be quasi-static
t_hold = 5;             % hold at I = 0 after the ramp-down (s)
Iup    = @(t) Imax*(t/t_loop);
Idown  = @(t) max(Imax*(1 - t/t_loop), 0);
opts   = odeset(opts,'MaxStep',0.01);
[t_lu,x_lu] = ode45(@(t,x) wire_ode(x,Iup(t),dxidT_heat(x(1),p),p), [0 t_loop], [p.Tamb; 1], opts);
xi0 = x_lu(end,2);
[t_ld,x_ld] = ode45(@(t,x) wire_ode(x,Idown(t),dxidT_cool(x(1),xi0,p),p), [0 t_loop+t_hold], x_lu(end,:).', opts);
T_lu = x_lu(:,1);  I_lu = Iup(t_lu);    zone_u = (T_lu >= p.As_t) & (T_lu <= p.Af_t);
T_ld = x_ld(:,1);  I_ld = Idown(t_ld);  zone_d = (T_ld >= p.Mf_t) & (T_ld <= p.Ms_t);
new_figure();
plot(I_lu,T_lu,'r-','LineWidth',2); hold on;
plot(I_ld,T_ld,'b-','LineWidth',2);
plot(I_lu(zone_u),T_lu(zone_u),'r-','LineWidth',4.5);
plot(I_ld(zone_d),T_ld(zone_d),'b-','LineWidth',4.5);
k_u = round(numel(T_lu)*0.85);  k_d = round(numel(T_ld)*0.15);   % points that carry the labels
text(I_lu(k_u),T_lu(k_u),'  heating \rightarrow','Color','r','FontWeight','bold','VerticalAlignment','top');
text(I_ld(k_d),T_ld(k_d),'\leftarrow cooling  ','Color','b','FontWeight','bold',...
     'HorizontalAlignment','right','VerticalAlignment','bottom');
ylim([20 170]);
mark_levels([p.Mf_t p.Ms_t p.As_t p.Af_t],{' M_f',' M_s',' A_s',' A_f'});
xlabel('Current I (A)'); ylabel('Temperature T (\circC)'); grid on;
legend('Heating branch (I ramp-up)','Cooling branch (I ramp-down)',...
       'Heating transformation zone (latent heat absorbed)',...
       'Cooling transformation zone (latent heat released)','Location','northwest');
set(gcf,'Renderer','painters');
fprintf('\n--- Hysteresis loop (triangular current, %.0f s up + %.0f s down) ---\n', t_loop, t_loop);
fprintf('Heating transformation (A_s-A_f) occurs at I = %.3f -> %.3f A\n', min(I_lu(zone_u)), max(I_lu(zone_u)));
fprintf('Cooling transformation (M_s-M_f) occurs at I = %.3f -> %.3f A\n', max(I_ld(zone_d)), min(I_ld(zone_d)));

%% 9) Quantitative summary (Table 5.1)
i_h = [find(in_heat,1,'first') find(in_heat,1,'last')];   % entry and exit of the heating plateau
i_c = [find(in_cool,1,'first') find(in_cool,1,'last')];   % entry and exit of the cooling plateau
Tq_h = linspace(p.As_t,p.Af_t,400);
Tq_c = linspace(p.Mf_t,p.Ms_t,400);
[Cpk_h,k_h] = max(p.cp - p.L_lat*dxidT_heat(Tq_h,p));        % peak effective specific heat
[Cpk_c,k_c] = max(p.cp - p.L_lat*dxidT_cool(Tq_c,xiA0,p));
[Qconv_end,Qrad_end] = heat_losses(T_h(end),p);
fprintf('\n=== Appendix A, baseline model: quantitative summary (problem statement) ===\n');
fprintf('--- Heating phase (0 -> %.1f s, I: 0 -> %.2f A) ---\n', theat, Imax);
fprintf('Enters transformation (A_s = %.0f degC) at t = %.2f s, I = %.3f A\n', p.As_t, t_full(i_h(1)), I_full(i_h(1)));
fprintf('Leaves transformation (A_f = %.0f degC) at t = %.2f s, I = %.3f A\n', p.Af_t, t_full(i_h(2)), I_full(i_h(2)));
fprintf('Width of the heating latent-heat plateau: %.3f s\n', diff(t_full(i_h)));
fprintf('Baseline specific heat cp             = %.1f J/(kg.K)\n', p.cp);
fprintf('Peak effective specific heat (heating) = %.1f J/(kg.K)  (%.1fx cp, at T = %.1f degC)\n', Cpk_h, Cpk_h/p.cp, Tq_h(k_h));
fprintf('\n--- Cooling phase (switch-off at t = %.1f s, I = 0) ---\n', theat);
fprintf('Enters transformation (M_s = %.0f degC) at t = %.2f s\n', p.Ms_t, t_full(i_c(1)));
fprintf('Leaves transformation (M_f = %.0f degC) at t = %.2f s\n', p.Mf_t, t_full(i_c(2)));
fprintf('Width of the cooling latent-heat plateau: %.3f s\n', diff(t_full(i_c)));
fprintf('Peak effective specific heat (cooling) = %.1f J/(kg.K)  (%.1fx cp, at T = %.1f degC)\n', Cpk_c, Cpk_c/p.cp, Tq_c(k_c));
fprintf('\nPeak temperature reached (end of heating) = %.2f degC\n', T_h(end));
fprintf('Radiative loss at that temperature (eps=%.2f) = %.4f mW  (%.2f%% of convective loss = %.4f mW)\n', ...
    p.epsilon, Qrad_end*1e3, 100*Qrad_end/Qconv_end, Qconv_end*1e3);

%% ============================================================
%  Local functions (constants are passed in the struct p)
% ============================================================
function dxdt = wire_ode(x,I,dxidT,p)
    % Energy balance of the wire. State x = [T; xi]. dxidT is the slope of the
    % active branch (heating or cooling) at the present temperature.
    [Qloss,Qrad] = heat_losses(x(1),p);
    Ceff = p.m*p.cp - p.m*p.L_lat*dxidT;
    dTdt = (I^2*p.R(x(2)) - Qloss - Qrad)/Ceff;
    dxdt = [dTdt; dxidT*dTdt];
end

function s = dxidT_heat(T,p)
    % Liang-Rogers heating branch, martensite -> austenite, zero outside A_s..A_f
    s = -0.5*p.a_A*sin(p.a_A*(T - p.As_t)).*(T > p.As_t & T < p.Af_t);
end

function s = dxidT_cool(T,xi0,p)
    % Liang-Rogers cooling branch, austenite -> martensite, zero outside M_f..M_s.
    % xi0 = martensite fraction at the start of cooling.
    s = -(1-xi0)/2*p.a_M*sin(p.a_M*(T - p.Mf_t)).*(T > p.Mf_t & T < p.Ms_t);
end

function [Qloss,Qrad] = heat_losses(T,p)
    % Convective and radiative losses to the ambient (W)
    Qloss = p.h_conv*p.Asurf*(T - p.Tamb);
    Qrad  = p.epsilon*p.sigma_SB*p.Asurf*((T + 273.15)^4 - (p.Tamb + 273.15)^4);
end

function new_figure()
    % Common figure size and font of the thesis figures
    figure('Color','w','Position',[100 100 900 507],'DefaultAxesFontSize',13);
end

function mark_levels(levels,names)
    % Dashed horizontal lines at the transformation temperatures
    xl = xlim;
    for k = 1:numel(levels)
        plot(xl,levels([k k]),'--k','LineWidth',1,'HandleVisibility','off');
        text(xl(1),levels(k),names{k},'VerticalAlignment','bottom');
    end
end

function plot_heating(xdata,T,xname,p)
    % Heating curve with the transformation zone highlighted in red
    zone = (T >= p.As_t) & (T <= p.Af_t);
    new_figure();
    plot(xdata,T,'b-','LineWidth',2); hold on;
    plot(xdata(zone),T(zone),'r-','LineWidth',3);
    mark_levels([p.As_t p.Af_t],{' A_s',' A_f'});
    xlabel(xname); ylabel('Temperature T (\circC)'); grid on;
    legend('Normal Joule heating','Transformation zone (latent heat absorption)','Location','northwest');
end
