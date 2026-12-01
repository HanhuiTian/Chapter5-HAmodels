// RANK with the HANK steady state and the same government bond supply.
var Y C N w Div Tr Pi R r re z;
varexo epsI;
parameters beta chi sigma varphi mu kappa A rss Yss B phi_pi phi_y rho_i rho_z sigma_i;
sigma=2; varphi=2; mu=1.2; kappa=.1; A=1; rss=.005; Yss=1; B=1;
beta=1/(1+rss); chi=A^(1+varphi)/(mu*Yss^(sigma+varphi));
phi_pi=1.5; phi_y=.125; rho_i=.7; rho_z=.5; sigma_i=.0025;
model;
 Y=A*N;
 Div=Y-w*N-mu/(mu-1)/(2*kappa)*log(Pi)^2*Y;
 Tr=B-(1+r)*B;
 log(Pi)=kappa*(w/A-1/mu)+Y(+1)/Y*log(Pi(+1))/(1+r(+1));
 log(R/(1+rss))=rho_i*log(R(-1)/(1+rss))+(1-rho_i)*(phi_pi*log(Pi)+phi_y*log(Y/Yss))+z;
 1+r=R(-1)/Pi;
 1+re=R/Pi(+1);
 z=rho_z*z(-1)+epsI;
 C^(-sigma)=beta*(1+r(+1))*C(+1)^(-sigma);
 chi*N^varphi=w*C^(-sigma);
 // Bond market clearing sets household assets equal to constant real B.
 C+B=(1+r)*B+w*N+Div+Tr;
end;
steady_state_model;
 Y=Yss; C=Yss; N=Yss/A; w=A/mu; Div=Yss-w*N;
 Tr=-rss*B; Pi=1; R=1+rss; r=rss; re=rss; z=0;
end;
shocks;
 var epsI; stderr sigma_i;
end;
