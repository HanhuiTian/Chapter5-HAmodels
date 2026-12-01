function Aiyagari_main(mode)
% 默认读取保存结果；'solve' 重新求解各风险情景与加密网格。
if nargin<1,mode='figures';end
assert(any(strcmpi(mode,{'figures','solve'})),'使用 figures 或 solve。');
here=fileparts(mfilename('fullpath'));old=pwd;cd(here);
cleanup=onCleanup(@()cd(old));addpath(here);
out=fullfile(here,'results');if ~isfolder(out),mkdir(out);end
figs=fullfile(here,'figures');if ~isfolder(figs),mkdir(figs);end
if strcmpi(mode,'figures')
    copyfile(fullfile(here,'reference_results','HA_results.mat'),out);
end
HA_main(mode);
plot_aiyagari_slide_results;
% 按课件说明，以保存的均衡价格演示时间迭代与分布迭代。
plot_consumption_time_iteration;
plot_joint_distribution_iteration;
fprintf('完成：数值在 results，八幅教学图在 figures。\n');
end
