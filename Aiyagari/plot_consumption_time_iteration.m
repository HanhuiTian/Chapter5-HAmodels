function plot_consumption_time_iteration(mode)
% 使用已有Aiyagari示例的参数、网格、均衡价格和初值，记录家庭时间迭代。
% 直接运行重新计算；传入 'plot' 只读取本目录MAT文件重绘。
% 固定均衡价格，不重估总量均衡，均衡输入取自 results/HA_results.mat。
% 按课件对消费线性插值，再计算边际效用。已有Dynare结果采用边际效用插值。
% 两者收敛政策的最大相对差约0.75%；改用边际效用插值可复核已有结果。
% 本文件记录独立Euler时间迭代的实际路径，不读取Dynare内部迭代日志。
if nargin<1,mode='solve';end
here=fileparts(mfilename('fullpath'));
datafile=fullfile(here,'results','consumption_time_iteration.mat');
if strcmpi(mode,'plot')
    load(datafile,'p','a','e','P','r','w','history','errors','iterations','baseline_difference');
else
    source=fullfile(here,'results','HA_results.mat');
    saved=load(source,'p','baseline');p=saved.p;b=saved.baseline;
    a=b.a(:);e=b.e(:);P=b.P;r=b.r;w=b.w;
    cash=(1+r)*a'+w*e;
    c=.05*cash+.5*w*e; % 与HA_equilibrium.m的冷启动初值相同
    history=zeros(numel(e),numel(a),2501);history(:,:,1)=c;
    errors=zeros(2500,1);tol=1e-8;
    for n=1:2500
        % 下界为零。先检验约束，再对内部状态的Euler残差做二分求根。
        lo=zeros(size(cash));hi=cash-1e-12;
        constrained=euler_gap(lo,c,cash,a,P,p.beta,1+r,p.gamma)>=0;
        for j=1:42
            mid=(lo+hi)/2;
            gap=euler_gap(mid,c,cash,a,P,p.beta,1+r,p.gamma);
            hi(gap>=0)=mid(gap>=0);lo(gap<0)=mid(gap<0);
        end
        ap=(lo+hi)/2;ap(constrained)=0;
        next=cash-ap;
        errors(n)=max(abs(next-c),[],'all');
        history(:,:,n+1)=next;c=next;
        if mod(n,25)==0,fprintf('Iteration %d: policy change %.3e\n',n,errors(n));end
        if errors(n)<tol,break;end
    end
    assert(errors(n)<tol,'政策函数未收敛。');
    iterations=n;history=history(:,:,1:n+1);errors=errors(1:n);
    baseline_difference=max(abs(c-b.c),[],'all');
    fprintf('Converged at %d; difference from saved Dynare policy %.3e\n',n,baseline_difference);
    baseline_relative_difference=max(abs(c-b.c)./b.c,[],'all');
    fprintf('Maximum relative difference: %.3e\n',baseline_relative_difference);
    interpolation_method='linear consumption interpolation before marginal utility';
    save(datafile,'p','a','e','P','r','w','history','errors','iterations',...
        'baseline_difference','baseline_relative_difference','interpolation_method');
end

% 图中只截取a<=30的局部范围；储存和求解始终使用完整的180点资产网格。
% 深色圆点抽样展示真实储存格点。实线沿资产方向按完整网格线性插值。
% 灰色横连线辅助显示网格，不代表离散劳动效率状态之间进行插值。
selected=unique([1:6:find(a<=30,1,'last'),find(a<=30,1,'last')]);
xfine=unique([linspace(0,a(selected(end)),500),a(a<=a(selected(end)))']);
stages=[0,5,25,iterations];
colors=[.82 .35 .13;.67 .49 .12;.13 .53 .45;.12 .34 .67];
zmax=max(history(:,a<=a(selected(end)),stages+1),[],'all')*1.04;
f=figure('Visible','off','Color','w','Position',[80 60 1550 1100]);
tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
for k=1:4
    ax=nexttile(tl);hold(ax,'on');c=history(:,:,stages(k)+1);
    % 不填充曲面，直接显示格点及其连接关系。
    for m=selected
        plot3(ax,repmat(a(m),size(e)),e,c(:,m),':','Color',[.68 .70 .73],'LineWidth',.7);
    end
    for j=1:numel(e)
        cf=interp1(a,c(j,:),xfine,'linear');
        plot3(ax,xfine,repmat(e(j),size(xfine)),cf,'Color',colors(k,:),'LineWidth',1.4);
    end
    [aa,ee]=meshgrid(a(selected),e);
    scatter3(ax,aa(:),ee(:),reshape(c(:,selected),[],1),13,[.15 .18 .22],'filled');
    set(ax,'FontName','Microsoft YaHei','FontSize',12,'Color','w','GridAlpha',.13,...
        'XLim',[0 a(selected(end))],'YLim',[e(1) e(end)],'ZLim',[0 zmax]);
    xlabel(ax,'期初资产 a','FontSize',14);ylabel(ax,'劳动效率 e','FontSize',14);
    zlabel(ax,'消费 c^{(n)}(a,e)','FontSize',14,'Interpreter','tex');
    view(ax,[-48 25]);grid(ax,'on');box(ax,'off');
    if k==1,label='初始猜测：n = 0';elseif k==4,label=sprintf('收敛结果：n = %d',iterations);
    else,label=sprintf('第 %d 轮迭代',stages(k));end
    title(ax,label,'FontName','Microsoft YaHei','FontSize',18,'FontWeight','normal');
end
% 保留格点与插值的统一图例。
h1=plot3(ax,NaN,NaN,NaN,'o','Color',[.15 .18 .22],'MarkerFaceColor',[.15 .18 .22]);
h2=plot3(ax,NaN,NaN,NaN,'-','Color',colors(4,:),'LineWidth',1.5);
lg=legend(ax,[h1 h2],{'储存格点（抽样显示）','资产方向的线性插值'},...
    'Orientation','horizontal','Box','off','FontName','Microsoft YaHei','FontSize',13);
lg.Layout.Tile='south';
exportgraphics(f,fullfile(here,'figures','consumption_time_iteration.png'),'Resolution',250);
savefig(f,fullfile(here,'figures','consumption_time_iteration.fig'));close(f);
end

function gap=euler_gap(ap,c,cash,a,P,beta,R,gamma)
expected=zeros(size(ap));
for j=1:size(P,2)
    future=reshape(interp1(a,c(j,:),ap(:),'linear','extrap'),size(ap));
    expected=expected+P(:,j).*future.^(-gamma);
end
gap=(cash-ap).^(-gamma)-beta*R*expected;
end
