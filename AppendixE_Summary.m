function AppendixE_Summary()
%% ============================================================
%  AppendixE_Summary.m           (Appendix E of the thesis)
%  One run that reproduces the main results of the four models of
%  Appendices A to D from the same equations, for checking the numbers of
%  Chapters 5 and 6.
%
%  What this file prints and draws
%    - Table 6.1: baseline, heating, cooling and self-sensing models
%    - the supplementary runs of Sections 4.5, 5.2, 5.3 and 6.7:
%        feed-forward WITHOUT the latent term, hybrid design (composite wire
%        driven by FF-LHC) and the cooling-target sweep
%    - Figure 6.1: actuation power of Method 1 and Method 2
%
%  Structure: one outer function and local functions. All four models share
%  the same wire (wire_parameters) and the same physics functions.
%
%  Note: the sensor noise of the self-sensing model is seeded with
%  rand/randn('seed',1), so its realistic run uses a different noise realization from Appendix D.
%
%  Run : type AppendixE_Summary in MATLAB R2018a or later (no toolboxes).
%        The figure is only displayed; nothing is saved to disk.
% ============================================================
close all;
p  = wire_parameters();
r1 = run_baseline(p);
r2 = run_heating(p);
r3 = run_cooling(p);
r4 = run_selfsensing(p);

%% Table 6.1
fprintf('\n--- Table 6.1 (thesis): consolidated summary ---\n');
row = @(name,value,fmt) fprintf(['%-46s ' fmt '\n'], name, value);
row('Baseline: peak Ceff ratio, heating (x cp)',    r1.ratio_h,     '%14.2f');
row('Baseline: peak Ceff ratio, cooling (x cp)',    r1.ratio_c,     '%14.2f');
row('Baseline: heating plateau width (s)',          r1.width_h,     '%14.3f');
row('Baseline: cooling plateau width (s)',          r1.width_c,     '%14.3f');
row('Heating: Method 1 time-to-A_f (s)',            r2.m1.t_end,    '%14.2f');
row('Heating: Method 2 time-to-A_f (s)',            r2.m2.t_end,    '%14.2f');
row('Heating: Method 2 speedup vs Method 1',        gain(r2.m2.t_end,r2.m1.t_end),  '%13.1f%%');
row('Heating: Method 1 energy (mJ)',                r2.m1.E_mJ,     '%14.2f');
row('Heating: Method 2 energy (mJ)',                r2.m2.E_mJ,     '%14.2f');
row('Heating: dilution-only speedup (isolation)',   gain(r2.m1.t_end,r2.iso.t_end), '%13.1f%%');
row('Cooling: Method 1 time-to-M_f (s)',            r3.m1.t_end,    '%14.2f');
row('Cooling: Method 2 time-to-M_f (s)',            r3.m2(1).t_end, '%14.2f');
row('Cooling: Method 2 speedup vs Method 1',        gain(r3.m2(1).t_end,r3.m1.t_end), '%13.1f%%');
row('Cooling: Method 2 auxiliary energy (mJ)',      r3.m2(1).E_mJ,  '%14.2f');
row('Cooling: dilution-only speedup (isolation)',   gain(r3.m1.t_end,r3.iso.t_end), '%13.1f%%');
row('Self-sensing: oracle time-to-A_f (s)',         r2.m2.t_end,    '%14.2f');
row('Self-sensing: realistic time-to-A_f (s)',      r4.t_Af,        '%14.2f');
row('Self-sensing: oracle ceiling recovered',       100*(1 - abs(r4.t_Af-r2.m2.t_end)/r2.m2.t_end), '%13.1f%%');
row('Self-sensing: RMS error, observable (C)',      r4.rms_obs,     '%14.2f');
row('Self-sensing: RMS error, dead-reckon (C)',     r4.rms_dead,    '%14.2f');
row('Self-sensing: settling error T_ss - T_set (C)', r4.dT_ss,       '%14.2f');
row('Self-sensing: latent-heat delay removed',      100*(r2.nolat.t_end-r4.t_Af)/(r2.nolat.t_end-r2.m2.t_end), '%13.1f%%');

%% Supplementary runs
fprintf('\n--- Supplementary runs (Sections 4.5, 5.2, 5.3, 6.7) ---\n');
row('Heating: FF without latent term, t_Af (s)',    r2.nolat.t_end, '%14.2f');
row('Heating: FF without latent term, energy (mJ)', r2.nolat.E_mJ,  '%14.1f');
row('Heating: latent-term gain, time',              gain(r2.m2.t_end,r2.nolat.t_end), '%13.1f%%');
row('Heating: latent-term gain, energy',            gain(r2.m2.E_mJ,r2.nolat.E_mJ),   '%13.1f%%');
row('Heating: hybrid design, t_Af (s)',             r2.hybrid.t_end,'%14.2f');
row('Heating: hybrid design, energy (mJ)',          r2.hybrid.E_mJ, '%14.1f');
fprintf('Cooling: cooling-target sweep\n');
fprintf('   %10s %10s %10s %12s\n', 'target (s)', 't_Mf (s)', 'E_aux (mJ)', 'peak Q (mW)');
fprintf('   %10.0f %10.2f %10.1f %12.1f\n', [r3.targets; r3.m2.t_end; r3.m2.E_mJ; r3.m2.peak_mW]);

%% Figure 6.1: dotted lines mark the end of the transformation of each method
figure('Color','w','Position',[100 100 1100 560],'DefaultAxesFontSize',13);
subplot(1,2,1);
plot_power(r2.m1, r2.m2, [0 25], [0 80], 'Heating leg', 'Electrical power P = I^2R (mW)');
legend('Method 1: composite (ramp)','Method 2: FF-LHC','Location','northeast');
subplot(1,2,2);
plot_power(r3.m1, r3.m2(1), [0 5], [0 16], 'Cooling leg', 'Auxiliary cooling power Q_{active} (mW)');
legend('Method 1: passive (0 mW)','Method 2: active FF cooling','Location','northeast');
end

function p = wire_parameters()
% Wire, composite and target values shared by the four models (Tables 4.1, 4.2)
d = 150e-6; Lwire = 10e-3; rho_m = 6450;            % diameter (m), length (m), density (kg/m^3)
phi = 0.15; rho_filler = 2260;                      % filler fraction (-), filler density (kg/m^3)
Ac = pi*(d/2)^2;                                    % cross-sectional area (m^2)
p.cp = 837; p.cp_filler = 710; p.L_lat = 24000;     % specific heats (J/kg.K), latent heat (J/kg)
p.h_conv = 120; p.Tamb = 25; p.epsilon = 0.3;       % convection (W/m^2.K), ambient (degC), emissivity
p.sigma_SB = 5.670374419e-8;                        % Stefan-Boltzmann constant (W/m^2.K^4)
p.As_t = 68; p.Af_t = 78; p.Ms_t = 52; p.Mf_t = 42;  % transformation temperatures (degC)
p.a_A = pi/(p.Af_t-p.As_t);                         % Liang-Rogers heating constant (1/degC)
p.a_M = pi/(p.Ms_t-p.Mf_t);                         % Liang-Rogers cooling constant (1/degC)
p.Asurf = pi*d*Lwire;                               % lateral surface area (m^2)
p.R_A = 1.00e-6*Lwire/Ac;                           % resistance, austenite (ohm)
p.R_M = 0.80e-6*Lwire/Ac;                           % resistance, martensite (ohm)
p.m = rho_m*Ac*Lwire;                               % pure wire mass (kg)
p.m_SMA = (1-phi)*p.m;                              % active mass of the composite (kg)
p.m_filler = phi*rho_filler*Ac*Lwire;               % filler mass of the composite (kg)
p.theat = 10; p.Tset = p.Af_t+12; p.Ilimit = 0.4;   % heating time (s), target (degC), current ceiling (A)
p.rate = (p.Tset-p.Tamb)/p.theat;                   % requested heating rate (degC/s)
end

function s = run_baseline(p)
% Baseline of Appendix A: current ramp 0 -> 0.4 A in 10 s, then natural cooling
opts = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',p.theat/2000);
[t_h,x_h] = ode45(@(t,x) wire_ode(x,0.4*t/p.theat,0,dxidT_heat(x(1),p),p.m,0,p), [0 p.theat], [p.Tamb;1], opts);
xi0 = x_h(end,2);                                   % martensite fraction at switch-off
opts = odeset(opts,'MaxStep',0.05);
[t_c,x_c] = ode45(@(t,x) wire_ode(x,0,0,dxidT_cool(x(1),xi0,p),p.m,0,p), [0 60], x_h(end,:).', opts);
in_h = t_h(x_h(:,1)>=p.As_t & x_h(:,1)<=p.Af_t);    % times inside the heating window
in_c = t_c(x_c(:,1)>=p.Mf_t & x_c(:,1)<=p.Ms_t);    % times inside the cooling window
s.width_h = in_h(end)-in_h(1);
s.width_c = in_c(end)-in_c(1);
s.ratio_h = max(p.cp - p.L_lat*dxidT_heat(linspace(p.As_t,p.Af_t,400),p))/p.cp;
s.ratio_c = max(p.cp - p.L_lat*dxidT_cool(linspace(p.Mf_t,p.Ms_t,400),xi0,p))/p.cp;
end

function s = run_heating(p)
% Heating comparison of Appendix B with two supplementary controllers
Iset  = sqrt(heat_loss(p.Tset,p)/p.R_A);            % holding current of the austenitic wire (A)
Iramp = @(t,x) Iset*min(t/p.theat,1);               % Method 1: ramp, then hold
s.m1     = heat_wire(Iramp, p.m_SMA, p.m_filler, p);                                              % Method 1
s.m2     = heat_wire(@(t,x) Iff_cmd(x(1),x(2),Ceff_heat(x(1),p.m,0,p),p), p.m, 0, p);             % Method 2
s.iso    = heat_wire(Iramp, p.m, 0, p);                                                           % isolation check
s.nolat  = heat_wire(@(t,x) Iff_cmd(x(1),x(2),p.m*p.cp,p), p.m, 0, p);                            % no latent term
s.hybrid = heat_wire(@(t,x) Iff_cmd(x(1),x(2),Ceff_heat(x(1),p.m_SMA,p.m_filler,p),p), p.m_SMA, p.m_filler, p);
end

function s = heat_wire(Icmd,m_act,m_fil,p)
% Solve one heating run with the current law Icmd(t,x); time and energy up to A_f
opts = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.01);
[t,x] = ode45(@(t,x) wire_ode(x,Icmd(t,x),0,dxidT_heat(x(1),p),m_act,m_fil,p), [0 45], [p.Tamb;1], opts);
P = zeros(size(t));
for k = 1:numel(t), P(k) = Icmd(t(k),x(k,:))^2*Rwire(x(k,2),p); end
s = transition_result(t, P, find(x(:,1)>=p.Af_t,1,'first'));
end

function s = run_cooling(p)
% Cooling comparison of Appendix C; the first target (10 s) is the Table 5.3 case
Qmax = 5*p.h_conv*p.Asurf*(p.Tset-p.Tamb);          % ceiling of the cooling actuator (W)
s.targets = [10 5 3 2 1];                           % target times from Tset to M_f (s)
s.m1  = cool_wire(@(T) 0, p.m_SMA, p.m_filler, p);  % Method 1, passive
s.iso = cool_wire(@(T) 0, p.m, 0, p);               % isolation check, passive pure wire
for j = 1:numel(s.targets)
  rate = (p.Mf_t-p.Tset)/s.targets(j);              % requested cooling rate (degC/s)
  s.m2(j) = cool_wire(@(T) Qactive_cmd(T,rate,Qmax,p), p.m, 0, p);
end
end

function s = cool_wire(Qcmd,m_act,m_fil,p)
% Solve one cooling run with the auxiliary power Qcmd(T); time and energy to M_f
opts = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.02);
[t,x] = ode45(@(t,x) wire_ode(x,0,Qcmd(x(1)),dxidT_cool(x(1),0,p),m_act,m_fil,p), [0 60], [p.Tset;0], opts);
P = zeros(size(t));
for k = 1:numel(t), P(k) = Qcmd(x(k,1)); end
s = transition_result(t, P, find(x(:,1)<=p.Mf_t,1,'first'));
end

function s = transition_result(t,P,i)
% Time, energy and peak power up to sample i, where the transformation ends
s = struct('t',t, 'P',P, 't_end',t(i), 'E_mJ',1e3*trapz(t(1:i),P(1:i)), 'peak_mW',1e3*max(P(1:i)));
end

function s = run_selfsensing(p)
% Realistic self-sensing run of Appendix D (its oracle is Method 2 of run_heating)
rand('seed',1); randn('seed',1);
pn = p; pn.h_conv = 110; pn.epsilon = 0.35;         % controller model with wrong losses
sigma_R = 0.002; dt = 0.005; N = round(45/dt);      % noise (ohm), loop period (s), number of steps
alpha = dt/(0.05+dt);                               % low-pass coefficient, 50 ms time constant
x_true = [p.Tamb;1]; x_hat = x_true;                % true and estimated state [T; xi]
T_true = p.Tamb*ones(N+1,1); err = zeros(N+1,1); observable = false(N+1,1);
for k = 1:N
  I = Iff_cmd(x_hat(1),x_hat(2),Ceff_heat(x_hat(1),p.m,0,p),pn);
  x_true = rk4_step(x_true,I,dt,p);
  R_meas = Rwire(x_true(2),p) + sigma_R*randn();
  xi_raw = min(max((R_meas-p.R_A)/(p.R_M-p.R_A),0),1);
  x_pred = rk4_step(x_hat,I,dt,pn);                 % prediction with the controller model
  x_hat  = [x_pred(1); x_hat(2)+alpha*(xi_raw-x_hat(2))];
  observable(k+1) = x_hat(2)>0.03 && x_hat(2)<0.97;
  if observable(k+1)                                % correction inside the window
    T_meas = p.As_t + (1/p.a_A)*acos(min(max(2*x_hat(2)-1,-1),1));
    x_hat(1) = x_hat(1) + 0.5*(T_meas-x_hat(1));
  end
  T_true(k+1) = x_true(1); err(k+1) = x_true(1)-x_hat(1);
end
s.t_Af = (find(T_true>=p.Af_t,1,'first')-1)*dt;
s.dT_ss = T_true(end)-p.Tset;
s.rms_obs = sqrt(mean(err(observable).^2));
s.rms_dead = sqrt(mean(err(~observable).^2));
end

function x = rk4_step(x,I,dt,p)
% One fourth-order Runge-Kutta step with the current held constant
f = @(x) wire_ode(x,I,0,dxidT_heat(x(1),p),p.m,0,p);
k1 = f(x); k2 = f(x+dt/2*k1); k3 = f(x+dt/2*k2); k4 = f(x+dt*k3);
x = x + dt/6*(k1+2*k2+2*k3+k4);
x(2) = min(max(x(2),0),1);
end

function dxdt = wire_ode(x,I,Qactive,dxidT,m_act,m_fil,p)
% Energy balance, state x = [T; xi]. dxidT is the slope of the active branch,
% m_act the transforming mass and m_fil the filler mass (0 for a pure wire).
Ceff = m_act*p.cp - m_act*p.L_lat*dxidT + m_fil*p.cp_filler;
dTdt = (I^2*Rwire(x(2),p) - heat_loss(x(1),p) - Qactive)/Ceff;
dxdt = [dTdt; dxidT*dTdt];
end

function R = Rwire(xi,p)
% Resistance from the martensite fraction, Equation (2.8) (ohm)
R = p.R_A + (p.R_M-p.R_A)*xi;
end

function Q = heat_loss(T,p)
% Convective and radiative losses to the ambient (W)
Q = p.h_conv*p.Asurf*(T-p.Tamb) + p.epsilon*p.sigma_SB*p.Asurf*((T+273.15)^4-(p.Tamb+273.15)^4);
end

function s = dxidT_heat(T,p)
% Liang-Rogers heating branch, zero outside A_s..A_f
s = -0.5*p.a_A*sin(p.a_A*(T-p.As_t)).*(T>p.As_t & T<p.Af_t);
end

function s = dxidT_cool(T,xi0,p)
% Liang-Rogers cooling branch, zero outside M_f..M_s; xi0 = fraction at its start
s = -(1-xi0)/2*p.a_M*sin(p.a_M*(T-p.Mf_t)).*(T>p.Mf_t & T<p.Ms_t);
end

function C = Ceff_heat(T,m_act,m_fil,p)
% Effective heat capacity on the heating branch (J/K)
C = m_act*p.cp - m_act*p.L_lat*dxidT_heat(T,p) + m_fil*p.cp_filler;
end

function I = Iff_cmd(T,xi,C,p)
% Feed-forward law, Equation (2.9). C is the heat capacity the controller
% believes in: with latent heat (FF-LHC) or m*cp (without the latent term).
I = min(sqrt(max(0,C*p.rate*(T<p.Tset) + heat_loss(T,p))/Rwire(xi,p)), p.Ilimit);
end

function Q = Qactive_cmd(T,rate,Qmax,p)
% Extra cooling power for the requested rate; no request below M_f
C = p.m*p.cp - p.m*p.L_lat*dxidT_cool(T,0,p);
Q = min(max(-C*rate*(T>p.Mf_t) - heat_loss(T,p),0), Qmax);
end

function g = gain(new,ref)
% Reduction of new relative to ref (%)
g = 100*(ref-new)/ref;
end

function plot_power(a,b,xrange,yrange,name,yname)
% Power of Method 1 (a) and Method 2 (b) with their transition times
c = {[0.2 0.5 0.3],[0.1 0.3 0.7]};
plot(a.t,a.P*1e3,'--','Color',c{1},'LineWidth',2); hold on;
plot(b.t,b.P*1e3,'-','Color',c{2},'LineWidth',2);
xlim(xrange); ylim(yrange);
plot(a.t_end*[1 1],[0 0.8*yrange(2)],':','Color',c{1},'LineWidth',1.5,'HandleVisibility','off');
plot(b.t_end*[1 1],[0 0.8*yrange(2)],':','Color',c{2},'LineWidth',1.5,'HandleVisibility','off');
xlabel('Time t (s)'); ylabel(yname); title(name); grid on;
end
