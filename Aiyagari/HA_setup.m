function [M,o]=HA_setup(p)
% 在build目录预处理一次；后续各利率、风险情景复用Dynare生成的方程。
here=fileparts(mfilename('fullpath'));
setup_dynare;
build=fullfile(here,'build');if ~isfolder(build),mkdir(build);end
copyfile(fullfile(here,'aiyagari.mod'),fullfile(build,'aiyagari.mod'));
old=pwd;cleanup=onCleanup(@()cd(old));cd(build);
dynare aiyagari.mod noclearall nolog;
M=evalin('base','M_');opt=evalin('base','options_');o=opt.heterogeneity;
for name={'beta','gamma','alpha','delta','A'}
    M.params(strcmp(M.param_names,name{1}))=p.(name{1});
end
o.time_iteration.tol=p.policy_tol;
o.time_iteration.max_iter=2500;
o.time_iteration.early_stopping=0;
o.time_iteration.verbosity=0;
o.time_iteration.solver_tolf=1e-12;
o.time_iteration.solver_tolx=1e-12;
o.time_iteration.solver_stop_on_error=true;
o.forward.tol=p.distribution_tol;
o.forward.max_iter=40000;
o.forward.verbosity=0;
o.calibration.verbosity=0;
% 保留生成方程所在目录，函数退出后恢复调用者工作目录。
addpath(build);
end
