// Aiyagari家庭模块由Dynare时间迭代求解，总量价格由外层利率迭代给定。
heterogeneity_dimension households;
var(heterogeneity=households) c a;
varexo(heterogeneity=households) e;
var Y r w K;
parameters beta gamma alpha delta A L;
beta=0.96;
gamma=2;
alpha=0.36;
delta=0.08;
A=1;
L=1;

model(heterogeneity=households);
    [name='Euler equation and borrowing constraint']
    c^(-gamma)-beta*(1+r(+1))*c(+1)^(-gamma)=0 _|_ a>=0;
    [name='Household budget']
    c+a=(1+r)*a(-1)+w*e;
end;

model;
    Y=A*K(-1)^alpha*L^(1-alpha);
    r=alpha*A*(K(-1)/L)^(alpha-1)-delta;
    w=(1-alpha)*A*(K(-1)/L)^alpha;
    [name='Capital market clearing']
    K=SUM(a);
end;

// 本文件只预处理一次。HA_main.m反复调用Dynare的异质性稳态接口。
