function AppendixK4_ControllerCompare()
%% ============================================================
%  AppendixK4_ControllerCompare.m   (Appendix K, Tables 5.6 and K.4)
%  FF-LHC against a much simpler drive that uses the SAME resistance
%  measurement and the SAME estimator (model of Appendix D):
%
%    LHC : feed-forward latent-heat compensation, 10 s reference
%    CC  : constant 0.4 A until the estimated martensite fraction falls
%          below a threshold (0.03, 0.10 or 0.20), then the holding current
%          that the controller's own model gives for Tset
%
%  Each drive is run on
%    - four fixed cases: nominal plant and three resistance errors
%    - 100 random plants for each resistance error range (+-0.5, 1, 2%), with
%      the same random draws as AppendixK1_MonteCarlo.m
%  All plants of a group are simulated side by side as row vectors.
%
%  Run : type AppendixK4_ControllerCompare in MATLAB R2018a or later.
%        Nothing is saved to disk.
% ============================================================
drives = {'LHC',0,   'FF-LHC'; ...              % type, switching threshold, printed name
          'CC', 0.03,'0.4 A, xi<0.03'; ...
          'CC', 0.10,'0.4 A, xi<0.10'; ...
          'CC', 0.20,'0.4 A, xi<0.20'};
fixed  = {'nominal',1,1; 'R_A -1%',0.99,1; 'R_A -2%',0.98,1; 'R_A,R_M +2%',1.02,1.02};   % name, R_A and R_M scale
for c = 1:size(drives,1)
    fprintf('\n== %s ==\n', drives{c,3});
    for s = 1:size(fixed,1)
        o = simulate(drives{c,1}, drives{c,2}, 1, 0, fixed{s,2}, fixed{s,3}, 1);
        fprintf('%-12s t_Af %7.3f s  E %7.2f mJ  Ipk %.3f A  T_max %6.1f C  T_ss-T_set %+6.2f C\n', ...
            fixed{s,1}, o.t, o.E, o.Ipk, o.Tmax, o.off);
    end
    for Rerr = [0.005 0.01 0.02]
        N = 100; rng(12345,'twister');
        U = 2*rand(N,4)' - 1;                   % uniform draws between -1 and 1
        o = simulate(drives{c,1}, drives{c,2}, 1+0.10*U(1,:), 2*U(2,:), 1+Rerr*U(3,:), 1+Rerr*U(4,:), 1:N);
        fprintf(['MC R+-%.1f%%   t_Af mean %6.3f [%6.3f %6.3f]  no A_f %d  overheat>5 %3.0f%%  worst %+6.1f C' ...
            '  peak>T_set+5 %3.0f%%  T_max %6.1f  T_ss>=A_f+5 %3.0f%%\n'], 100*Rerr, mean(o.t(~isnan(o.t))), min(o.t), max(o.t), ...
            sum(isnan(o.t)), 100*mean(o.off>5), max(o.off), 100*mean(o.Tmax>95), max(o.Tmax), 100*mean(o.off+90-o.Af>=5));
    end
end
end

function o = simulate(drive,threshold,sL,dT,sA,sM,seeds)
% Closed-loop runs of n plants at once.
%   sL, sA, sM : plant latent heat, R_A and R_M relative to the controller's values
%   dT         : shift of the plant's A_s and A_f (degC);  seeds : noise seeds
n = numel(seeds); one = ones(1,n);
d = 150e-6; Lw = 10e-3; Ac = pi*(d/2)^2; Ts = 90; Imax = 0.4;                      % wire, target (degC), ceiling (A)
E = struct('RA',1.00e-6*Lw/Ac*one,'RM',0.80e-6*Lw/Ac*one,'As',68*one,'L',24000*one, ...
    'h',110,'e',0.35,'m',6450*Ac*Lw,'cp',837,'S',pi*d*Lw,'Ta',25);                 % controller model
P = E; P.h = 120; P.e = 0.30;                                                      % true plants
P.RA = E.RA.*sA; P.RM = E.RM.*sM; P.As = E.As+dT; P.L = E.L.*sL;
dt = 0.005; N = round(45/dt); alpha = dt/(0.05+dt);                                % 200 Hz loop, 50 ms filter
Z = zeros(N,n);
for k = 1:n, rng(seeds(k),'twister'); Z(:,k) = randn(N,1); end                     % noise sequences
T = E.Ta*one; x = one; Th = T; xh = one;                                           % true and estimated states
switched = false(1,n); energy = 0*one; P_old = 0*one;
Ihold = sqrt(heat_loss(Ts,E)/E.RA(1));                                             % nominal holding current (A)
o = struct('t',NaN(1,n),'E',NaN(1,n),'Tmax',T,'Ipk',0*one,'Af',P.As+10);
for k = 1:N
    if strcmp(drive,'LHC')                                                         % current command
        C = E.m*(E.cp - E.L.*dxidT(Th,E));
        I = min(sqrt(max(0,C.*((Ts-E.Ta)/10*(Th < Ts)) + heat_loss(Th,E))./Rwire(xh,E)),Imax);
    else
        switched = switched | (xh < threshold);
        I = Imax*one; I(switched) = Ihold;
    end
    o.Ipk = max(o.Ipk,I.*isnan(o.t));                                              % peak current before A_f
    P_now = I.^2.*Rwire(x,P);                                                      % Joule power (W)
    if k > 1, energy = energy + 0.5*(P_old+P_now)*dt; end
    P_old = P_now;
    hit = isnan(o.t) & T >= o.Af;                                                  % plants that just reached A_f
    o.t(hit) = (k-1)*dt; o.E(hit) = 1e3*energy(hit);
    [T,x] = rk4_step(T,x,I,dt,P); o.Tmax = max(o.Tmax,T);                          % true plants
    xi_raw = min(max((Rwire(x,P) + 0.002*Z(k,:) - E.RA)./(E.RM-E.RA),0),1);        % xi from the noisy resistance
    Th = rk4_step(Th,xh,I,dt,E);                                                   % prediction of T
    xh = xh + alpha*(xi_raw-xh);                                                   % filtered xi
    b = xh > 0.03 & xh < 0.97;                                                     % observable plants
    T_meas = 68 + acos(min(max(2*xh-1,-1),1))*10/pi;
    Th(b) = Th(b) + 0.5*(T_meas(b)-Th(b));                                         % correction of T
end
o.off = T - Ts;                                                                    % settling error (degC)
end

function R = Rwire(x,p)
% Resistance from the martensite fraction, Equation (2.8) (ohm)
R = p.RA + (p.RM-p.RA).*x;
end

function s = dxidT(T,p)
% Liang-Rogers heating branch for a 10 degC window, zero outside it
s = -0.5*pi/10*sin(pi/10*(T-p.As)).*(T > p.As & T < p.As+10);
end

function Q = heat_loss(T,p)
% Convective and radiative losses to the ambient (W)
Q = p.S*(p.h*(T-p.Ta) + p.e*5.670374419e-8*((T+273.15).^4 - (p.Ta+273.15)^4));
end

function [dT,dx] = wire_ode(T,x,I,p)
% Energy balance of the wires
s = dxidT(T,p);
dT = (I.^2.*Rwire(x,p) - heat_loss(T,p))./(p.m*(p.cp - p.L.*s));
dx = s.*dT;
end

function [T,x] = rk4_step(T,x,I,dt,p)
% One fourth-order Runge-Kutta step with the current held constant
[a,A] = wire_ode(T,x,I,p);
[b,B] = wire_ode(T+dt/2*a,x+dt/2*A,I,p);
[c,C] = wire_ode(T+dt/2*b,x+dt/2*B,I,p);
[d,D] = wire_ode(T+dt*c,x+dt*C,I,p);
T = T + dt/6*(a+2*b+2*c+d);
x = min(max(x + dt/6*(A+2*B+2*C+D),0),1);
end
