// Single asset HANK with fixed real government debt and residual transfers.
heterogeneity_dimension households;
var(heterogeneity=households) c n ns a Va;
varexo(heterogeneity=households) e;
var Y C N w Div Tr Pi R r re z;
varexo epsI;
parameters beta chi sigma varphi mu kappa A bbar rss Yss B phi_pi phi_y rho_i rho_z sigma_i;
beta=.97; chi=.77; sigma=2; varphi=2;
mu=1.2; kappa=.1; A=1; bbar=1; rss=.005; Yss=1; B=1;
phi_pi=1.5; phi_y=.125; rho_i=.7; rho_z=.5; sigma_i=.0025;

model(heterogeneity=households);
 [name='Euler and borrowing limit']
 c^(-sigma)-beta*Va(+1)=0 _|_ a>=-bbar;
 [name='Household budget']
 c+a=(1+r)*a(-1)+w*e*n+Div+Tr;
 [name='Marginal value of assets'] Va=(1+r)*c^(-sigma);
 [name='Intratemporal condition'] chi*n^varphi=w*e*c^(-sigma);
 [name='Effective labor'] ns=e*n;
end;

model;
 [name='Production'] Y=A*N;
 [name='Dividends'] Div=Y-w*N-mu/(mu-1)/(2*kappa)*log(Pi)^2*Y;
 [name='Government budget'] Tr=B-(1+r)*B;
 [name='Rotemberg pricing'] log(Pi)=kappa*(w/A-1/mu)+Y(+1)/Y*log(Pi(+1))/(1+r(+1));
 [name='Taylor rule'] log(R/(1+rss))=rho_i*log(R(-1)/(1+rss))+(1-rho_i)*(phi_pi*log(Pi)+phi_y*log(Y/Yss))+z;
 [name='Realized real return'] 1+r=R(-1)/Pi;
 [name='Ex ante real rate'] 1+re=R/Pi(+1);
 [name='Policy shock'] z=rho_z*z(-1)+epsI;
 [name='Asset market clearing'] SUM(a)=B;
 [name='Labor market clearing'] SUM(ns)=N;
 [name='Consumption aggregation'] C=SUM(c);
end;
shocks;
 var epsI; stderr sigma_i;
end;
