function p=HANK_parameters
% 季度校准，与课件和讲义中的含政府债券版本一致。
p.beta=.971161296681061;p.chi=.768296939231334;
p.sigma=2;p.varphi=2;p.mu=1.2;p.kappa=.1;p.A=1;
p.bbar=1;p.B=1;
p.phi_pi=1.5;p.phi_y=.125;p.rho_i=.7;p.rho_z=.5;p.sigma_i=.0025;
p.rho_e=.966;p.sd_loge=.5;p.ne=7;
p.na=160;p.nd=1200;p.amax=50;p.T=300;p.H=40;
p.policy_tol=1e-9;p.distribution_tol=1e-12;
% 利率和产出的初始猜测，由资产与劳动市场出清重新求出。
p.rss=.01075;p.Yss=1;
p.dynare_path=setup_dynare;
end
