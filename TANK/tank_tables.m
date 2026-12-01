function tank_tables(out,tank,rank,irfs)
% LaTeX表格只输出数值行，报告主文档负责标题与排版。
fid=fopen(fullfile(out,'calibration_rows.tex'),'w');
items={'sigma','\sigma','跨期替代弹性的倒数';'varphi','\varphi','劳动供给弹性的倒数';...
 'epsilon','\epsilon','产品替代弹性';'theta','\theta','不调价概率';'beta','\beta','季度折现因子';...
 'chi','\chi','劳动负效用权重';'rhoA','\rho_A','TFP持续系数';'rhoi','\rho_i','利率平滑系数';...
 'phipi','\phi_\pi','通胀反应系数';'phix','\phi_x','产出反应系数';...
 'sigA','\sigma_A','TFP创新标准差';'sigi','\sigma_i','利率规则创新标准差';...
 'lambda','\lambda','HTM人口占比';'rhoT','\rho_\tau','转移持续系数';'sigT','\sigma_\tau','转移创新/GDP标准差'};
for k=1:size(items,1)
 f=items{k,1};if k>12,rv='---';else,rv=sprintf('%.6g',rank.p.(f));end
 fprintf(fid,'$%s$ & %s & %.6g & %s %s\n',items{k,2},rv,tank.p.(f),items{k,3},'\\');
end
fclose(fid);
fid=fopen(fullfile(out,'steady_rows.tex'),'w');
items={'A','A';'Pi','\Pi';'R','R';'Q','Q';'N','N';'Y','Y=C';'w','w';'mc','mc';...
 'pstar','p^*';'Delta','\Delta';'D','D';'M1','M_1';'M2','M_2';...
 'CR','C_R';'CH','C_H';'NR','N_R';'NH','N_H';'tau','\tau'};
for k=1:size(items,1)
 f=items{k,1};if k>13,rv='---';else,rv=sprintf('%.6f',rank.s.(f));end
 fprintf(fid,'$%s$ & %s & %.6f %s\n',items{k,2},rv,tank.s.(f),'\\');
end
fclose(fid);
fid=fopen(fullfile(out,'impact_rows.tex'),'w');
shocknames={'ei','eT'};shocklabels={'降息','转移'};vars={'Y','CR','CH','N','Pi','R','realR'};
for j=1:2
 a=irfs.(shocknames{j}).tank;
 fprintf(fid,'%s',shocklabels{j});
 for k=1:numel(vars),fprintf(fid,' & %.3f',a.(vars{k})(1));end
 fprintf(fid,' %s\n','\\');
end
fclose(fid);
end
