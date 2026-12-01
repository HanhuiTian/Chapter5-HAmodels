function plot_joint_distribution_iteration(mode)
% 已有Aiyagari均衡价格和政策函数下的联合分布迭代演示。
% 使用原1600点分布网格，记录每轮完整分布，不修改已有均衡结果。
% 绘图与财富平稳分布页使用相同分箱：0:1.5:36，末箱包含全部右尾。
% 初始分布mu(j,m)=pe(j)/M；柱高为资产区间与效率状态的联合概率。
% 直接运行计算并绘图；传入'plot'只读取MAT文件重绘。
if nargin<1,mode='solve';end
here=fileparts(mfilename('fullpath'));
datafile=fullfile(here,'results','joint_distribution_iteration.mat');
if strcmpi(mode,'plot')
    load(datafile,'e','binned_history','wealth_edges','iterations');
else
    s=load(fullfile(here,'results','HA_results.mat'),'p','baseline');
    p=s.p;b=s.baseline;
    a=b.ad(:);e=b.e(:);P=b.P;pe=b.pe(:);r=b.r;w=b.w;
    ap=interp1(b.a,b.ap',a,'linear')';
    T=transition_matrix(a,ap,P);
    assert(max(abs(sum(T,2)-1))<1e-12,'转移概率行和必须为1。');
    ne=numel(e);na=numel(a);mu=repmat(pe/na,1,na);
    history=zeros(ne,na,1501);history(:,:,1)=mu;errors=zeros(5000,1);
    for q=1:5000
        next=reshape(T'*mu(:),ne,na);
        errors(q)=max(abs(next-mu),[],'all');
        history(:,:,q+1)=next;mu=next;
        if errors(q)<p.distribution_tol,break;end
    end
    assert(errors(q)<p.distribution_tol,'分布迭代未收敛。');
    iterations=q;history=history(:,:,1:q+1);errors=errors(1:q);
    assert(max(abs(squeeze(sum(sum(history,1),2))-1))<1e-10,'概率质量未守恒。');
    assert(min(history,[],'all')>=0,'出现负概率质量。');
    % 对照原模型分布，核验转移算法、平均资产和每根柱的概率质量。
    baseline_transition_error=sum(abs(T'*b.mu(:)-b.mu(:)));
    assert(baseline_transition_error<1e-8,'细网格转移与已有结果不一致。');
    mean_assets=sum(mu,1)*a;
    relative_asset_difference=mean_assets/b.Ks-1;
    wealth_edges=[0:1.5:36 Inf];nb=numel(wealth_edges)-1;
    bin=discretize(a,wealth_edges);
    binning=sparse((1:na)',bin,1,na,nb);
    binned_history=zeros(ne,nb,iterations+1);
    for k=1:iterations+1,binned_history(:,:,k)=history(:,:,k)*binning;end
    baseline_binned=b.mu*binning;
    binned_error=max(abs(binned_history(:,:,end)-baseline_binned),[],'all');
    distribution_error=sum(abs(mu-b.mu),'all');
    assert(binned_error<1e-7 && abs(relative_asset_difference)<1e-5,'与原模型的平稳分布不一致。');
    assert(max(abs(squeeze(sum(sum(binned_history,1),2))-1))<1e-10,'分箱未保持总概率质量。');
    grid_description='Original 1600-point distribution grid; bins match slide wealth distribution';
    save(datafile,'p','a','e','P','pe','r','w','ap','T','errors','iterations',...
        'mean_assets','relative_asset_difference','baseline_transition_error','grid_description',...
        'wealth_edges','binned_history','baseline_binned','binned_error','distribution_error');
    fprintf('Converged at q=%d; change=%.3g; fine-grid residual=%.3g\n',q,errors(q),baseline_transition_error);
    fprintf('Mean assets %.9f; relative difference %.8f%%; maximum bin error %.3g\n',...
        mean_assets,100*relative_asset_difference,binned_error);
end

stages=[0 10 50 iterations];
colors=[.82 .35 .13;.67 .49 .12;.13 .53 .45;.10 .32 .66];
ne=numel(e);nb=numel(wealth_edges)-1;
zmax=ceil(100*max(binned_history(:,:,stages+1),[],'all'));
f=figure('Visible','off','Color','w','Position',[80 60 1550 1100]);
positions=[.065 .59 .38 .33;.565 .59 .38 .33;...
           .065 .16 .38 .33;.565 .16 .38 .33];
xt=unique(round(linspace(1,nb,4)));xtlabels=cell(size(xt));
for k=1:numel(xt)
    m=xt(k);
    if m==nb,xtlabels{k}=sprintf('≥%g',wealth_edges(m));
    else,xtlabels{k}=sprintf('%g–%g',wealth_edges(m),wealth_edges(m+1));end
end
for k=1:4
    ax=axes(f,'Position',positions(k,:));hold(ax,'on');
    draw_bars(ax,100*binned_history(:,:,stages(k)+1),colors(k,:));
    set(ax,'FontName','Microsoft YaHei','FontSize',12,'Color','w','GridAlpha',.12,...
        'XLim',[.5 nb+.5],'YLim',[.5 ne+.5],'ZLim',[0 zmax],...
        'XTick',xt,'XTickLabel',xtlabels,'XTickLabelRotation',0,...
        'YTick',1:ne,'YTickLabel',compose('%.2f',e));
    xlabel(ax,'期初资产 a（区间）','FontSize',14);
    ylabel(ax,'劳动效率 e','FontSize',14);
    zlabel(ax,'家庭比例（%）','FontSize',14);
    view(ax,[-48 25]);grid(ax,'on');box(ax,'off');
end
h=gobjects(1,4);
for k=1:4
    h(k)=plot3(ax,NaN,NaN,NaN,'s','MarkerSize',9,'Color',colors(k,:),...
        'MarkerFaceColor',colors(k,:));
end
labels={'初始分布：q = 0','q = 10','q = 50',sprintf('平稳分布：q = %d',iterations)};
lg=legend(ax,h,labels,'Orientation','horizontal','Box','off',...
    'FontName','Microsoft YaHei','FontSize',13);
lg.Position=[.14 .015 .72 .035];
exportgraphics(f,fullfile(here,'figures','joint_distribution_iteration.png'),'Resolution',250);
savefig(f,fullfile(here,'figures','joint_distribution_iteration.fig'));
close(f);
end

function T=transition_matrix(a,ap,P)
% 行为当前状态，列为下一期状态；资产转移使用相邻格点线性权重。
[ne,na]=size(ap);a=a(:);
rows=[];cols=[];values=[];
for j=1:ne
    x=min(max(ap(j,:)',a(1)),a(end));
    lo=discretize(x,[-Inf;a(2:end-1);Inf]);
    weight=(x-a(lo))./(a(lo+1)-a(lo));
    from=(0:na-1)'*ne+j;
    for k=1:ne
        rows=[rows;from;from];
        cols=[cols;(lo-1)*ne+k;lo*ne+k];
        values=[values;(1-weight)*P(j,k);weight*P(j,k)];
    end
end
T=sparse(rows,cols,values,ne*na,ne*na);
end

function draw_bars(ax,mass,color)
% 每个资产区间和效率状态独立绘制一根柱。
[ne,na]=size(mass);n=ne*na;V=zeros(8*n,3);F=zeros(6*n,4);C=zeros(6*n,3);
faces=[1 2 3 4;1 2 6 5;2 3 7 6;3 4 8 7;4 1 5 8;5 6 7 8];
shade=[.7;.85;.7;.85;.7;1];
for m=1:na
    for j=1:ne
        b=(m-1)*ne+j;z=mass(j,m);x0=m-.39;x1=m+.39;y0=j-.32;y1=j+.32;
        V((b-1)*8+(1:8),:)=[x0 y0 0;x1 y0 0;x1 y1 0;x0 y1 0;...
            x0 y0 z;x1 y0 z;x1 y1 z;x0 y1 z];
        F((b-1)*6+(1:6),:)=faces+(b-1)*8;
        C((b-1)*6+(1:6),:)=shade*color;
    end
end
patch(ax,'Vertices',V,'Faces',F,'FaceVertexCData',C,'FaceColor','flat',...
    'EdgeColor',.65+.35*color,'LineWidth',.15);
end
