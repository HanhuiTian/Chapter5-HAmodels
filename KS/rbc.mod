// 固定劳动的标准随机增长模型，与KS使用相同技术和冲击。
var Y C I r w K A;
varexo epsA;
parameters beta gamma alpha delta L rhoA sigmaA Abar;
beta=.96; gamma=2; alpha=.36; delta=.08; L=1;
rhoA=.9; sigmaA=.01; Abar=1;
model;
 C^(-gamma)=beta*(1+r(+1))*C(+1)^(-gamma);
 Y=A*K(-1)^alpha*L^(1-alpha);
 r=alpha*A*(K(-1)/L)^(alpha-1)-delta;
 w=(1-alpha)*A*(K(-1)/L)^alpha;
 I=K-(1-delta)*K(-1);
 Y=C+I;
 log(A/Abar)=rhoA*log(A(-1)/Abar)+epsA;
end;
steady_state_model;
 A=Abar;
 r=1/beta-1;
 K=L*(alpha*A/(r+delta))^(1/(1-alpha));
 Y=A*K^alpha*L^(1-alpha);
 I=delta*K;
 C=Y-I;
 w=(1-alpha)*Y/L;
end;
shocks;
 var epsA; stderr sigmaA;
end;

