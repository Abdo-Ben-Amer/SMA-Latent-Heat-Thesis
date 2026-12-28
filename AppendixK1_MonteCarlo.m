function AppendixK1_MonteCarlo()
%% ============================================================
%  AppendixK1_MonteCarlo.m       (Appendix K of the thesis, Table K.1)
%  Parametric Monte Carlo study of the self-sensing controller of
%  AppendixD_SelfSensing.m (Section 5.4).
%
%  In each of the N = 100 cases the PLANT differs at random from what the
%  controller assumes:
%    - latent heat within +-10%
%    - A_s and A_f shifted together within +-2 degC
%    - R_A and R_M within +-0.5% or +-1%
%    - a different sensor-noise sequence
%  The study is run with the wrong loss model of Appendix D (h 110,
%  emissivity 0.35) and again with a matched loss model.
%
%  Every case is compared with the oracle and with the feed-forward
%  controller without latent term, both run on the SAME perturbed plant.
%  Two criteria judge the settling temperature:
%    no overheating            : T_ss - T_set <= 5 degC
%    complete transformation   : T_ss >= A_f + 5 degC (A_f of that plant)
%
%  Results : Table K.1; the nominal check gives the runs of Sections 4.8, 5.4.
%  Run     : type AppendixK1_MonteCarlo in MATLAB R2018a or later. It takes
%            about half an hour; nothing is saved to disk.
% ============================================================
Tset = 90;                                  % target temperature (degC)
model = {'loss mismatch (h 110, eps 0.35) as in Appendix D','NO loss-model mismatch'};

%% 1) Nominal check: no perturbation, noise seed 1 (the run of Appendix D)
fprintf('Nominal check (no perturbation, seed 1):\n');
for matched = [false true]
    z = self_sensing_run(1, 0, 1, 1, 1, matched);
    fprintf('  %-48s t_Af %.3f  oracle %.3f  without latent term %.3f  T_ss-T_set %.2f\n', ...
        model{1+matched}, z.t_Af, z.t_oracle, z.t_nolat, z.T_ss-Tset);
end

%% 2) Monte Carlo: both loss models, both resistance error ranges
N = 100;
name = {'t_Af (s)','Eq. (4.16) %','delay removed %','T_ss - T_set','T_ss - A_f'};
for matched = [false true]
    for Rerr = [0.005 0.01]
        rng(12345,'twister');
        U = 2*rand(N,4) - 1;                % uniform draws between -1 and 1
        out = zeros(N,5);
        for k = 1:N
            z = self_sensing_run(k, 2*U(k,2), 1+Rerr*U(k,3), 1+Rerr*U(k,4), 1+0.10*U(k,1), matched);
            out(k,:) = [z.t_Af, 100*(1 - abs(z.t_Af-z.t_oracle)/z.t_oracle), ...
                100*(z.t_nolat-z.t_Af)/(z.t_nolat-z.t_oracle), z.T_ss-Tset, z.T_ss-z.Af];
        end
        fprintf('\nR error +-%.1f%%, L +-10%%, A_s/A_f +-2 C, N=%d, %s\n', 100*Rerr, N, model{1+matched});
        for j = 1:5
            v = out(:,j);
            fprintf('  %-18s mean %8.3f std %7.3f min %8.3f max %8.3f  p5 %8.3f p95 %8.3f\n', ...
                name{j}, mean(v), std(v), min(v), max(v), pctile(v,5), pctile(v,95));
        end
        over = out(:,4) > 5;  complete = out(:,5) >= 5;
        fprintf('  |T_ss-T_set|<=5: %.0f%%  overheat (T_ss-T_set>5): %.0f%%  T_ss>=A_f+5: %.0f%%  both criteria met: %.0f%%\n', ...
            100*mean(abs(out(:,4))<=5), 100*mean(over), 100*mean(complete), 100*mean(~over & complete));
    end
end
end

function r = self_sensing_run(seed,dT,sA,sM,sL,matched)
% One closed-loop run of the model of Appendix D on a perturbed plant.
%   seed    : noise seed
%   dT      : shift of the plant's A_s and A_f (degC)
%   sA, sM  : plant R_A and R_M relative to the values assumed by the estimator
%   sL      : plant latent heat relative to the value assumed by the controller
%   matched : true = the controller knows the true loss parameters
rng(seed,'twister');
d = 150e-6; Lwire = 10e-3; Ac = pi*(d/2)^2; As = 68; Af = 78; Tamb = 25;                 % wire (Table 4.1)
ctl = struct('m',6450*Ac*Lwire,'cp',837,'L',24000,'As',As,'Af',Af,'aA',pi/(Af-As), ...   % controller model
    'RA',1.00e-6*Lwire/Ac,'RM',0.80e-6*Lwire/Ac,'S',pi*d*Lwire,'h',110,'e',0.35, ...
    'Tamb',Tamb,'Tset',Af+12,'rate',(Af+12-Tamb)/10,'Ilimit',0.4);
plant = ctl;                                                                             % true plant
plant.h = 120; plant.e = 0.30; plant.L = sL*ctl.L; plant.RA = sA*ctl.RA; plant.RM = sM*ctl.RM;
plant.As = As+dT; plant.Af = Af+dT;
if matched, ctl.h = plant.h; ctl.e = plant.e; end
nolat = plant; nolat.L = 0;                                                              % no latent term
r = struct('t_oracle',ideal_run(plant,plant), 't_nolat',ideal_run(plant,nolat), 'Af',plant.Af);
dt = 0.005; N = round(45/dt); alpha = dt/(0.05+dt);                                      % 200 Hz loop, 50 ms filter
x = [Tamb;1]; xh = x; r.t_Af = NaN;                                                      % true and estimated [T; xi]
for k = 1:N
    I = Iff_cmd(xh,ctl);                                                                 % controller
    x = rk4_step(x,I,dt,plant);                                                          % true wire
    if isnan(r.t_Af) && x(1) >= plant.Af, r.t_Af = k*dt; end
    R_meas = Rwire(x(2),plant) + 0.002*randn();                                          % noisy resistance
    xi_raw = min(max((R_meas-ctl.RA)/(ctl.RM-ctl.RA),0),1);
    x_pred = rk4_step(xh,I,dt,ctl);                                                      % prediction
    xh = [x_pred(1); xh(2) + alpha*(xi_raw-xh(2))];                                      % filtered xi
    if xh(2) > 0.03 && xh(2) < 0.97                                                      % correction of T
        xh(1) = xh(1) + 0.5*(As + acos(min(max(2*xh(2)-1,-1),1))/ctl.aA - xh(1));
    end
end
r.T_ss = x(1);                                                                           % settling temperature
end

function t_Af = ideal_run(plant,ctl)
% Time to A_f with the true state known; ctl holds the model used by the controller
opts  = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.01);
[t,x] = ode45(@(t,x) wire_ode(x,Iff_cmd(x,ctl),plant), [0 45], [plant.Tamb;1], opts);
t_Af  = t(find(x(:,1) >= plant.Af,1,'first'));
end

function R = Rwire(xi,p)
% Resistance from the martensite fraction, Equation (2.8) (ohm)
R = p.RA + (p.RM-p.RA)*xi;
end

function s = dxidT(T,p)
% Liang-Rogers heating branch, zero outside A_s..A_f
s = -0.5*p.aA*sin(p.aA*(T-p.As))*(T > p.As && T < p.Af);
end

function Q = heat_loss(T,p)
% Convective and radiative losses to the ambient (W)
Q = p.h*p.S*(T-p.Tamb) + p.e*5.670374419e-8*p.S*((T+273.15)^4-(p.Tamb+273.15)^4);
end

function dx = wire_ode(x,I,p)
% Energy balance of the wire. State x = [T; xi].
s  = dxidT(x(1),p);
dx = [1; s]*(I^2*Rwire(x(2),p) - heat_loss(x(1),p))/(p.m*p.cp - p.m*p.L*s);
end

function x = rk4_step(x,I,dt,p)
% One fourth-order Runge-Kutta step with the current held constant
k1 = wire_ode(x,I,p); k2 = wire_ode(x+dt/2*k1,I,p); k3 = wire_ode(x+dt/2*k2,I,p); k4 = wire_ode(x+dt*k3,I,p);
x = x + dt/6*(k1+2*k2+2*k3+k4);
x(2) = min(max(x(2),0),1);
end

function I = Iff_cmd(x,p)
% Feed-forward law, Equation (2.9); hold once T_set is reached
C = p.m*p.cp - p.m*p.L*dxidT(x(1),p);
I = min(sqrt(max(0,C*p.rate*(x(1) < p.Tset) + heat_loss(x(1),p))/Rwire(x(2),p)), p.Ilimit);
end

function y = pctile(x,q)
% Percentile q of x with linear interpolation (no toolbox needed)
xs = sort(x(:));
y = interp1(1:numel(xs),xs,(q/100)*(numel(xs)-1)+1);
end
