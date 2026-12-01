// 最简KS模型。K为期末资本，对应讲义中的K_{t+1}。
heterogeneity_dimension households;
var(heterogeneity=households) c a;
varexo(heterogeneity=households) e;
var Y C I r w K A;
varexo epsA;
parameters beta gamma alpha delta L rhoA sigmaA Abar;
beta=.96; gamma=2; alpha=.36; delta=.08; L=1;
rhoA=.9; sigmaA=.01; Abar=1;
model(heterogeneity=households);
 c^(-gamma)-beta*(1+r(+1))*c(+1)^(-gamma)=0 _|_ a>=0;
 c+a=(1+r)*a(-1)+w*e;
end;
model;
 Y=A*K(-1)^alpha*L^(1-alpha);
 r=alpha*A*(K(-1)/L)^(alpha-1)-delta;
 w=(1-alpha)*A*(K(-1)/L)^alpha;
 K=SUM(a);
 C=SUM(c);
 I=K-(1-delta)*K(-1);
 log(A/Abar)=rhoA*log(A(-1)/Abar)+epsA;
end;
shocks;
 var epsA; stderr sigmaA;
end;

