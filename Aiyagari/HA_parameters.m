function p=HA_parameters
% 年度教学校准。sigma_eta表示对数劳动效率AR(1)创新的标准差。
p.beta=.96; p.gamma=2; p.alpha=.36; p.delta=.08; p.A=1;
p.rho=.9; p.sigma_eta=.20; p.risk_grid=[.10 .15 .20 .25 .30];
p.ne=7; p.na=180; p.nd=1600; p.amax=200;
p.policy_tol=2e-7; p.distribution_tol=1e-11; p.rate_tol=1e-9;
end
