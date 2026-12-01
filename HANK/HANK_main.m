function HANK_main(mode)
% 默认重绘保存结果；'solve' 重新求解均衡、SSJ、分组响应与基尼系数。
if nargin<1,mode='figures';end
assert(any(strcmpi(mode,{'figures','solve'})),'使用 figures 或 solve。');
here=fileparts(mfilename('fullpath'));old=pwd;cd(here);
cleanup=onCleanup(@()cd(old));addpath(here);
out=fullfile(here,'results');if ~isfolder(out),mkdir(out);end
figs=fullfile(here,'figures');if ~isfolder(figs),mkdir(figs);end
if strcmpi(mode,'figures')
    copyfile(fullfile(here,'reference_results','*.mat'),out);
    HANK_gov_document('figures');
else
    setup_dynare;
    HANK_gov_document('solve');
    HANK_gov_cohort_channels;
end
HANK_gov_slides;
fprintf('完成：数值在 results，四幅教学图在 figures。\n');
end
