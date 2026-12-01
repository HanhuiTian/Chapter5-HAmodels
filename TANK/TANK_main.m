function TANK_main(mode)
% 两类家庭NK教学模型：校准、Dynare求解、IRF和文档图表。
% 默认重绘保存结果；'solve' 重新求解模型。
if nargin<1,mode='figures';end
assert(any(strcmpi(mode,{'figures','solve'})),'使用 figures 或 solve。');
here=fileparts(mfilename('fullpath')); old=pwd;cd(here);
cleanup=onCleanup(@()cd(old));addpath(here);
out=fullfile(here,'results'); if ~isfolder(out),mkdir(out);end
if strcmpi(mode,'figures')
    copyfile(fullfile(here,'reference_results','TANK_results.mat'),out);
    s=load(fullfile(out,'TANK_results.mat'));
    tank_figures(here,s.tank,s.rank);
    return
end
setup_dynare;
build=fullfile(here,'build'); if ~isfolder(build),mkdir(build);end
for isTANK=0:1
    [p,s]=tank_calibration(.3*isTANK);
    if isTANK,name='tank_model';else,name='rank_model';end
    work=fullfile(build,name);if ~isfolder(work),mkdir(work);end
    copyfile(fullfile(here,'nk_model.mod'),fullfile(work,[name '.mod']));
    % Dynare宏文件保存在build，便于对照实际送入求解器的数值。
    fid=fopen(fullfile(work,'calibration.inc'),'w');
    pn=fieldnames(p);
    for j=1:numel(pn)
        if ~isTANK && any(strcmp(pn{j},{'lambda','rhoT','sigT'})),continue;end
        fprintf(fid,'%s=%.17g;\n',pn{j},p.(pn{j}));
    end
    fprintf(fid,'steady_state_model;\n'); sn=fieldnames(s);
    for j=1:numel(sn)
        if ~isTANK && any(strcmp(sn{j},{'CR','CH','NR','NH','tau'})),continue;end
        fprintf(fid,'%s=%.17g;\n',sn{j},s.(sn{j}));
    end
    fprintf(fid,'end;\n');fclose(fid);
    cd(work);evalin('base',sprintf('dynare %s noclearall nograph -DTANK=%d',name,isTANK));
    M_=evalin('base','M_');oo_=evalin('base','oo_');options_=evalin('base','options_');
    [ev,bk,info]=check(M_,options_,oo_);assert(bk && info(1)==0,'BK条件不满足。');
    f=str2func([name '.static_resid']);res=f(oo_.steady_state,oo_.exo_steady_state,M_.params);
    assert(max(abs(res))<1e-9,'稳态残差过大。');
    result=struct('p',p,'s',s,'M_',M_,'oo_',oo_,'options_',options_,'roots',ev,'static_residual',max(abs(res)));
    save(fullfile(out,[name '_results.mat']),'-struct','result');
    if isTANK,tank=result;else,rank=result;end
    cd(here);
end
save(fullfile(out,'TANK_results.mat'),'tank','rank');
tank_figures(here,tank,rank);
tank_verify(here,tank,rank);
fprintf('完成：图像、数据与核验结果保存在 %s\n',out);
end
