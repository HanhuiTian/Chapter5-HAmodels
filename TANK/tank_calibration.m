function [p,s] = tank_calibration(htm_share)
% 第二章校准；chi用于使两套模型的稳态总劳动均为1。
p.sigma=1; p.varphi=1; p.epsilon=6; p.theta=.75;
p.rhoA=.8; p.rhoi=.8; p.phipi=1.5; p.phix=.125;
p.sigA=.01; p.sigi=.01/4;
p.lambda=htm_share; p.rhoT=.8; p.sigT=.01;
p.Ass=1; p.Piss=1.02^.25; p.Rss=1.04^.25;
p.beta=p.Piss/p.Rss;
s.A=p.Ass; s.Pi=p.Piss; s.R=p.Rss; s.N=1; s.Q=p.beta;
s.pstar=((1-p.theta*s.Pi^(p.epsilon-1))/(1-p.theta))^(1/(1-p.epsilon));
s.Delta=(1-p.theta)*s.pstar^(-p.epsilon)/(1-p.theta*s.Pi^p.epsilon);
s.mc=s.pstar*(p.epsilon-1)/p.epsilon ...
    *(1-p.theta*p.beta*s.Pi^p.epsilon)/(1-p.theta*p.beta*s.Pi^(p.epsilon-1));
s.w=s.A*s.mc; s.Y=s.A*s.N/s.Delta; s.C=s.Y; s.D=s.Y-s.w*s.N;
s.tau=0; p.Yss=s.Y;
if htm_share>0
    l=htm_share;
    % 共同的劳动负效用权重要求 NR^varphi*CR^sigma=NH^varphi*CH^sigma。
    f=@(nh) ((1-l*nh)/(1-l))^p.varphi*((s.Y-l*s.w*nh)/(1-l))^p.sigma ...
        -nh^p.varphi*(s.w*nh)^p.sigma;
    s.NH=fzero(f,[1e-8,min(1/l,s.Y/(l*s.w))-1e-8]);
    s.NR=(1-l*s.NH)/(1-l); s.CH=s.w*s.NH;
    s.CR=(s.Y-l*s.CH)/(1-l);
    p.chi=s.w/(s.NH^p.varphi*s.CH^p.sigma);
else
    s.CR=s.C; s.NR=s.N; s.CH=s.C; s.NH=s.N;
    p.chi=s.w/(s.N^p.varphi*s.C^p.sigma);
end
s.M1=s.Y*s.mc/(1-p.theta*p.beta*s.Pi^p.epsilon);
s.M2=s.Y/(1-p.theta*p.beta*s.Pi^(p.epsilon-1));
end
