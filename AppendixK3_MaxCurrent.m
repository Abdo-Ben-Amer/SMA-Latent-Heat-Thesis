function AppendixK3_MaxCurrent()
%% ============================================================
%  AppendixK3_MaxCurrent.m       (Appendix K of the thesis, Table K.3)
%  How fast can the wire of Appendix B be heated if the current is simply
%  held at its maximum? The current stays at Imax until Tset is reached and
%  then drops to the value that exactly balances the losses, so there is no
%  overshoot (the state is assumed to be known exactly).
%
%  Printed for Imax = 0.30, 0.35 and 0.40 A: time to A_f, Joule energy up to
%  A_f and highest temperature.
%
%  Run : type AppendixK3_MaxCurrent in MATLAB R2018a or later.
%        Nothing is saved to disk.
% ============================================================
d = 150e-6; Lw = 10e-3; Ac = pi*(d/2)^2; S = pi*d*Lw; m = 6450*Ac*Lw;    % geometry and mass
cp = 837; L = 24000; Tamb = 25; As = 68; Af = 78; aA = pi/(Af-As); Tset = Af+12;
opts = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.001);
fprintf('I_max (A) | t_Af (s) | E to A_f (mJ) | T_max (C)\n');
for Imax = [0.30 0.35 0.40]
    [t,x] = ode45(@(t,x) wire_ode(x,Imax), [0 20], [Tamb;1], opts);
    i = find(x(:,1) >= Af,1);
    P = zeros(i,1);
    for k = 1:i, [~,P(k)] = wire_ode(x(k,:),Imax); end
    fprintf('%9.2f | %8.3f | %13.1f | %9.2f\n', Imax, t(i), 1e3*trapz(t(1:i),P), max(x(:,1)));
end
    function [dx,P] = wire_ode(x,Imax)
        % Energy balance, state x = [T; xi]; P is the Joule power (W)
        T = x(1);
        s = -0.5*aA*sin(aA*(T-As))*(T > As && T < Af);                                   % dxi/dT
        Q = 120*S*(T-Tamb) + 0.3*5.670374419e-8*S*((T+273.15)^4-(Tamb+273.15)^4);        % losses (W)
        R = (1.00e-6 - 0.20e-6*x(2))*Lw/Ac;                                              % resistance (ohm)
        if T < Tset, I = Imax; else, I = min(sqrt(Q/R),Imax); end                        % full current, then hold
        P = I^2*R;
        dx = [1; s]*(P - Q)/(m*(cp - L*s));
    end
end
