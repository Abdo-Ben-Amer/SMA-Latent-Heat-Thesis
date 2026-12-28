%% ============================================================
%  AppendixD_SelfSensing.m       (Appendix D of the thesis, self-sensing model)
%  How much of the ORACLE performance of FF-LHC (Method 2 of
%  AppendixB_Heating.m) survives when the controller does not know T and
%  xi, but estimates them from a noisy resistance measurement?
%
%  Oracle run    : continuous time, true T and xi, true parameters.
%  Realistic run : 200 Hz loop. In every period
%    1) the controller computes the current from the ESTIMATES only;
%    2) the true wire advances one Runge-Kutta (RK4) step at that current;
%    3) the resistance is measured with Gaussian noise;
%    4) xi is found from the resistance and low-pass filtered;
%    5) T is predicted with the controller's own model, and corrected by
%       the inverted Liang-Rogers law only while xi is inside the window
%       (outside it the resistance says nothing about T: dead reckoning).
%
%  The controller's loss model is deliberately wrong (h 110 instead of 120,
%  emissivity 0.35 instead of 0.30) to represent imperfect calibration.
%
%  Results : Figures 5.15 to 5.18 and Table 5.4.
%  Run     : type AppendixD_SelfSensing in MATLAB R2018a or later.
%            Figures are only displayed; nothing is saved to disk.
% ============================================================
clear; clc; close all;
rng('default'); rng(1,'twister');        % fixed noise sequence, reproducible results

%% 1) True plant: wire properties and geometry (Table 4.1)
d     = 150e-6;         % wire diameter (m)
Lwire = 10e-3;          % modeled wire length (m)
Ac    = pi*(d/2)^2;     % cross-sectional area (m^2)
p.cp       = 837;       % specific heat (J/kg.K)
p.h_conv   = 120;       % true convection coefficient (W/m^2.K)
p.Tamb     = 25;        % ambient temperature (degC)
p.L_lat    = 24000;     % latent heat of transformation (J/kg)
p.As_t     = 68;        % austenite start temperature A_s (degC)
p.Af_t     = 78;        % austenite finish temperature A_f (degC)
p.epsilon  = 0.3;       % true surface emissivity (-)
p.sigma_SB = 5.670374419e-8;             % Stefan-Boltzmann constant (W/m^2.K^4)
p.Asurf = pi*d*Lwire;                    % lateral surface area (m^2)
p.m     = 6450*Ac*Lwire;                 % wire mass (kg), density 6450 kg/m^3
p.a_A   = pi/(p.Af_t - p.As_t);          % Liang-Rogers heating constant (1/degC)
p.R_A   = 1.00e-6*Lwire/Ac;              % resistance of the austenitic wire (ohm)
p.R_M   = 0.80e-6*Lwire/Ac;              % resistance of the martensitic wire (ohm)

%% 2) Controller target, same as Appendix B
theat    = 10;                           % reference heating time (s)
Tbig     = 45;                           % simulated time (s)
p.Tset   = p.Af_t + 12;                  % target temperature (degC)
p.Ilimit = 0.4;                          % current ceiling (A)
p.rate   = (p.Tset - p.Tamb)/theat;      % requested heating rate (degC/s)

%% 3) Controller model: same wire, wrong loss parameters
p_nom = p;
p_nom.h_conv  = 110;                     % convection coefficient assumed by the controller
p_nom.epsilon = 0.35;                    % emissivity assumed by the controller

%% 4) Sensor and estimator settings (Equation 4.14)
sigma_R     = 0.002;                     % resistance noise, standard deviation (ohm)
tau_filt    = 0.05;                      % time constant of the low-pass filter (s)
xi_deadzone = 0.03;                      % T is corrected only for 0.03 < xi < 0.97
L_gain      = 0.5;                       % weight of the temperature correction
dt          = 0.005;                     % loop period (s), 200 Hz
N           = round(Tbig/dt);            % number of periods
alpha_filt  = dt/(tau_filt+dt);          % discrete filter coefficient

%% 5) Oracle reference run
opts = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.01);
[t_oracle,x_oracle] = ode45(@(t,x) plant_deriv(x(1),x(2),Iff_cmd(x(1),x(2),p),p), [0 Tbig], [p.Tamb;1], opts);
I_oracle = arrayfun(@(T,xi) Iff_cmd(T,xi,p), x_oracle(:,1), x_oracle(:,2));

%% 6) Realistic run: closed loop on the estimated state
T_true = zeros(N+1,1);  T_true(1) = p.Tamb;  T_hat = T_true;     % true and estimated temperature
xi_true = ones(N+1,1);  xi_hat = xi_true;                        % true and estimated martensite fraction
I_log = zeros(N+1,1);   observable = false(N+1,1);
for k = 1:N
    I_log(k) = Iff_cmd(T_hat(k),xi_hat(k),p_nom);                                       % controller
    [T_true(k+1),xi_true(k+1)] = rk4_step(T_true(k),xi_true(k),I_log(k),dt,p);          % true wire
    R_meas = Rwire(xi_true(k+1),p) + sigma_R*randn();                                   % sensor
    xi_raw = min(max((R_meas - p.R_A)/(p.R_M - p.R_A),0),1);                            % xi from R
    xi_hat(k+1) = xi_hat(k) + alpha_filt*(xi_raw - xi_hat(k));                          % filter
    T_hat(k+1)  = rk4_step(T_hat(k),xi_hat(k),I_log(k),dt,p_nom);                       % prediction
    observable(k+1) = (xi_hat(k+1) > xi_deadzone) && (xi_hat(k+1) < 1-xi_deadzone);
    if observable(k+1)
        T_meas = p.As_t + (1/p.a_A)*acos(min(max(2*xi_hat(k+1)-1,-1),1));               % T from xi
        T_hat(k+1) = T_hat(k+1) + L_gain*(T_meas - T_hat(k+1));                         % correction
    end
end
t_disc = (0:N)'*dt;

%% 7) Quantitative comparison (Table 5.4)
i_o = find(x_oracle(:,1) >= p.Af_t,1,'first');    % first sample at or above A_f
i_r = find(T_true >= p.Af_t,1,'first');
t_o = t_oracle(i_o);  t_r = t_disc(i_r);
E_o = trapz(t_oracle(1:i_o), I_oracle(1:i_o).^2.*Rwire(x_oracle(1:i_o,2),p));   % energy to A_f (J)
E_r = trapz(t_disc(1:i_r), I_log(1:i_r).^2.*Rwire(xi_true(1:i_r),p));
err = T_true - T_hat;                             % estimation error (degC)
rms_of = @(e) sqrt(mean(e.^2));
fprintf('\n=== Appendix D, self-sensing model: realistic run vs oracle ceiling (FF-LHC) ===\n');
fprintf('Sensor noise sigma_R = %.1f mOhm, loop rate = %.0f Hz, model mismatch: h_conv %.0f->%.0f, epsilon %.2f->%.2f\n', ...
    sigma_R*1e3, 1/dt, p.h_conv, p_nom.h_conv, p.epsilon, p_nom.epsilon);
fprintf('Time to complete transformation (reach A_f=%.0f degC):\n', p.Af_t);
fprintf('  Oracle (ideal state, Method 2 of Appendix B) : %.2f s\n', t_o);
fprintf('  Realistic (self-sensing)                     : %.2f s\n', t_r);
fprintf('  --> performance recovered: %.1f%% (100%% = matches oracle exactly)\n', 100*(1 - abs(t_r-t_o)/t_o));
fprintf('Electrical energy to complete transformation:\n');
fprintf('  Oracle     : %.2f mJ\n', E_o*1e3);
fprintf('  Realistic  : %.2f mJ\n', E_r*1e3);
fprintf('Peak current, realistic: %.3f A (ceiling %.2f A)\n', max(I_log(1:i_r)), p.Ilimit);
fprintf('Settling error T_ss - T_set: %.2f degC\n', T_true(end) - p.Tset);
fprintf('State-estimation error (T_true - T_hat), RMS:\n');
fprintf('  overall                              : %.2f degC\n', rms_of(err));
fprintf('  while observable (corrected)         : %.2f degC\n', rms_of(err(observable)));
fprintf('  while NOT observable (dead-reckoning): %.2f degC\n', rms_of(err(~observable)));

%% 8) Figure 5.15: true temperature, oracle and realistic
c_o = [0.1 0.3 0.7];  c_r = [0.8 0.4 0.1];        % blue = oracle, orange = realistic
new_figure('Temperature T (\circC)');
plot(t_oracle,x_oracle(:,1),'-','Color',c_o,'LineWidth',2);
plot(t_disc,T_true,'-','Color',c_r,'LineWidth',2);
plot(xlim,[p.As_t p.As_t],':k','HandleVisibility','off'); text(0,p.As_t,' A_s','VerticalAlignment','bottom');
plot(xlim,[p.Af_t p.Af_t],':k','HandleVisibility','off'); text(0,p.Af_t,' A_f','VerticalAlignment','bottom');
legend('Oracle FF-LHC (true temperature)','Realistic FF-LHC (self-sensing)','Location','southeast');

%% 9) Figure 5.16: true and estimated temperature
new_figure('Temperature T (\circC)');
plot(t_disc,T_true,'-','Color',c_r,'LineWidth',2);
plot(t_disc,T_hat,'--','Color',[0.2 0.5 0.2],'LineWidth',1.5);
legend('True temperature (plant)','Estimated temperature (used by the controller)','Location','southeast');

%% 10) Figure 5.17: estimation error; the dotted line is high while xi is observable
new_figure('Estimation error (\circC)');
plot(t_disc,err,'-','Color',[0.6 0.1 0.1],'LineWidth',1.5);
plot(t_disc,double(observable)*5-2.5,':','Color',[0.5 0.5 0.5]);
ylim([-6 3]);

%% 11) Figure 5.18: current
new_figure('Current I (A)');
plot(t_disc,I_log,'-','Color',c_r,'LineWidth',1.5);
plot(t_oracle,I_oracle,'-','Color',c_o,'LineWidth',1.5);
ylim([0 0.4]);
legend('Realistic FF-LHC (self-sensing)','Oracle FF-LHC (true temperature)','Location','southeast');

%% ============================================================
%  Local functions (p = true plant, p_nom = controller model)
% ============================================================
function R = Rwire(xi,p)
    % Resistance from the martensite fraction, Equation (2.8) (ohm)
    R = p.R_A + (p.R_M - p.R_A)*xi;
end

function s = dxidT_heat(T,p)
    % Liang-Rogers heating branch, martensite -> austenite, zero outside A_s..A_f
    s = -0.5*p.a_A*sin(p.a_A*(T - p.As_t))*(T > p.As_t && T < p.Af_t);
end

function [Qloss,Qrad] = heat_losses(T,p)
    % Convective and radiative losses to the ambient (W)
    Qloss = p.h_conv*p.Asurf*(T - p.Tamb);
    Qrad  = p.epsilon*p.sigma_SB*p.Asurf*((T + 273.15)^4 - (p.Tamb + 273.15)^4);
end

function C = Ceff_wire(T,p)
    % Effective heat capacity including the latent heat (J/K)
    C = p.m*p.cp - p.m*p.L_lat*dxidT_heat(T,p);
end

function dxdt = plant_deriv(T,xi,I,p)
    % Energy balance of the wire, returns [dT/dt; dxi/dt]
    [Qloss,Qrad] = heat_losses(T,p);
    dTdt = (I^2*Rwire(xi,p) - Qloss - Qrad)/Ceff_wire(T,p);
    dxdt = [dTdt; dxidT_heat(T,p)*dTdt];
end

function [T,xi] = rk4_step(T,xi,I,dt,p)
    % One fourth-order Runge-Kutta step with the current held constant
    k1 = plant_deriv(T,xi,I,p);
    k2 = plant_deriv(T+dt/2*k1(1),xi+dt/2*k1(2),I,p);
    k3 = plant_deriv(T+dt/2*k2(1),xi+dt/2*k2(2),I,p);
    k4 = plant_deriv(T+dt*k3(1),xi+dt*k3(2),I,p);
    dx = dt/6*(k1 + 2*k2 + 2*k3 + k4);
    T  = T + dx(1);
    xi = min(max(xi + dx(2),0),1);
end

function I = Iff_cmd(T,xi,p)
    % FF-LHC law, Equation (2.9). The rate drops to zero (hold) at Tset.
    [Qloss,Qrad] = heat_losses(T,p);
    Qgen_req = Ceff_wire(T,p)*p.rate*(T < p.Tset) + Qloss + Qrad;
    I = min(sqrt(max(0,Qgen_req)/Rwire(xi,p)), p.Ilimit);
end

function new_figure(yname)
    % Common figure size, font and time axis of the four figures
    figure('Color','w','Position',[100 100 900 507],'DefaultAxesFontSize',13);
    axes('Box','on'); hold on; grid on;
    xlim([0 20]); xlabel('Time t (s)'); ylabel(yname);
end
