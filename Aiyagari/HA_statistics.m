function s=HA_statistics(s,p)
% 加权分布、当期一次性收入MPC，以及独立的均衡残差核验。
R=1+s.r;mu=s.mu;
c=interp1(s.a,s.c',s.ad,'linear')';
ap=interp1(s.a,s.ap',s.ad,'linear')';
assets=repmat(s.ad',p.ne,1);
s.C=sum(mu.*c,'all');s.Ks=sum(mu.*assets,'all');s.I=p.delta*s.K;
s.c_distribution=c;s.ap_distribution=ap;
s.mpc=diff(s.c,1,2)./(R*diff(s.a)');
s.a_mid=(s.a(1:end-1)+s.a(2:end))/2;
% 分段线性消费函数：使用右侧斜率计算一次性正向资源转移的局部MPC。
interval=discretize(s.ad,[-Inf;s.a(2:end-1);Inf]);
mpcd=s.mpc(:,interval);
s.mean_mpc=sum(mu.*mpcd,'all');
s.borrowing_share=sum(mu(ap<1e-7));s.zero_asset_share=sum(mu(:,1));
s.top_grid_mass=sum(mu(:,end));
s.gini_a=weighted_gini(assets(:),mu(:));
s.gini_c=weighted_gini(c(:),mu(:));
s.asset_quantiles=weighted_quantile(assets(:),mu(:),[.1 .5 .9 .99 .999]);
s.consumption_quantiles=weighted_quantile(c(:),mu(:),[.1 .5 .9 .99]);
s.top10_share=top_share(assets(:),mu(:),.1);
s.market_error=abs(s.Ks-s.K)/s.K;
s.resource_error=abs(s.Y-s.C-s.I)/s.Y;
s.mass_error=abs(sum(mu,'all')-1);
s.budget_error=max(abs(c+ap-R*assets-s.w*s.e),[],'all');
s.transition_error=sum(abs(forward_once(mu,ap,s.ad,s.P)-mu),'all');
% Euler残差以边际效用为单位归一化，并在非网格点作独立核验。
eu=0;comp=0;weightedEuler=0;
for j=1:p.ne
    future=zeros(1,p.nd);
    for k=1:p.ne
        future=future+s.P(j,k)*interp1(s.a,s.c(k,:),ap(j,:),'linear','extrap').^(-p.gamma);
    end
    gap=1-p.beta*R*future./c(j,:).^(-p.gamma);
    interior=ap(j,:)>1e-7;
    if any(interior),eu=max(eu,max(abs(gap(interior))));end
    weightedEuler=weightedEuler+sum(mu(j,interior).*abs(gap(interior)));
    if any(~interior),comp=max(comp,max(max(-gap(~interior),0)));end
end
s.euler_error=eu;s.euler_weighted_error=weightedEuler;s.constraint_error=comp;
assert(s.market_error<2e-5,'资本市场未出清。');
assert(s.resource_error<2e-5,'总资源约束残差过大。');
assert(s.mass_error<1e-10 && min(mu,[],'all')>=0,'分布质量不满足要求。');
assert(s.top_grid_mass<1e-6,'资产上界需要扩大。');
assert(min(s.c,[],'all')>0 && min(s.ap,[],'all')>=-1e-8,'家庭决策不可行。');
end

function next=forward_once(mu,ap,a,P)
% 独立实现一次直方图转移，用于核验Dynare返回的分布。
[ne,nd]=size(mu);byasset=zeros(ne,nd);
for j=1:ne
    x=min(max(ap(j,:)',a(1)),a(end));
    k=discretize(x,[-Inf;a(2:end-1);Inf]);
    q=(x-a(k))./(a(k+1)-a(k));
    byasset(j,:)=accumarray([k;k+1],[mu(j,:)'.*(1-q);mu(j,:)'.*q],[nd,1])';
end
next=P'*byasset;
end

function g=weighted_gini(x,w)
[x,ix]=sort(x);w=w(ix)/sum(w);F=[0;cumsum(w)];L=[0;cumsum(w.*x)/sum(w.*x)];
g=1-2*trapz(F,L);
end

function q=weighted_quantile(x,w,probs)
[x,ix]=sort(x);F=cumsum(w(ix))/sum(w);q=zeros(size(probs));
for k=1:numel(probs),q(k)=x(find(F>=probs(k),1));end
end

function share=top_share(x,w,fraction)
[x,ix]=sort(x,'descend');w=w(ix)/sum(w);used=min(w,max(0,fraction-[0;cumsum(w(1:end-1))]));
share=sum(used.*x)/sum(w.*x);
end
