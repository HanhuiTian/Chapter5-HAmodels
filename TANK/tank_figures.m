function tank_figures(here,tank,rank)
% 导出课件中的两项实验；纵轴为各变量相对自身稳态的百分比。
out=fullfile(here,'results'); names={'ei','eT'}; signs=[-1,1];
all_irfs=struct;
for j=1:2
    z=extract(tank,names{j},signs(j));
    if j==1,zr=extract(rank,names{j},signs(j));else,zr=[];end
    all_irfs.(names{j})=struct('tank',z,'rank',zr);
    fn=fieldnames(z);tab=table((0:119)','VariableNames',{'quarter'});
    for k=1:numel(fn),tab.(['TANK_' fn{k}])=z.(fn{k})(1:120);end
    if j==1
        rn=fieldnames(zr);
        for k=1:numel(rn),tab.(['RANK_' rn{k}])=zr.(rn{k})(1:120);end
    end
    writetable(tab,fullfile(out,['irf_' names{j} '.csv']));
end
save(fullfile(out,'irfs.mat'),'all_irfs');
tank_tables(out,tank,rank,all_irfs);
tank_slides_figures(out,fullfile(here,'figures'));
end

function z=extract(model,shock,sgn)
z=struct; names=model.M_.endo_names;
for k=1:numel(names)
    name=names{k};level=sgn*model.oo_.irfs.([name '_' shock])(:);
    if strcmp(name,'tau'),z.tau=100*level/model.s.Y;
    else,z.(name)=100*level/model.s.(name);end
end
% 一阶确定性IRF中，下一期通胀响应就是当前预期的下一期通胀响应。
z.realR=z.R-[z.Pi(2:end);0];
end
