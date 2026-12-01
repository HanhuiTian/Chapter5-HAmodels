// TANK=1: 两类家庭；TANK=0: 第二章RANK基准。
var C N w Q mc Y R Pi pstar M1 M2 Delta A D;
varexo eA ei;
parameters beta sigma varphi epsilon theta chi rhoA rhoi phipi phix sigA sigi;
parameters Ass Piss Rss Yss;
@#if TANK
 var CR CH NR NH tau;
 varexo eT;
 parameters lambda rhoT sigT;
@#endif

// 由TANK_main按未取整的校准值生成，包含参数赋值及稳态。
@#include "calibration.inc"

model;
@#if TANK
 CR^(-sigma)=beta*CR(+1)^(-sigma)*R/Pi(+1);
 chi*NR^varphi=CR^(-sigma)*w;
 chi*NH^varphi=CH^(-sigma)*w;
 CH=w*NH+tau/lambda;
 C=(1-lambda)*CR+lambda*CH;
 N=(1-lambda)*NR+lambda*NH;
 Q=beta*(CR/CR(-1))^(-sigma);
 tau=rhoT*tau(-1)+sigT*Yss*eT;
@#else
 C^(-sigma)=beta*C(+1)^(-sigma)*R/Pi(+1);
 chi*N^varphi=C^(-sigma)*w;
 Q=beta*(C/C(-1))^(-sigma);
@#endif
 mc=w/A;
 log(A/Ass)=rhoA*log(A(-1)/Ass)+sigA*eA;
 Y=C;
 log(R/Rss)=rhoi*log(R(-1)/Rss)+(1-rhoi)*(phipi*log(Pi/Piss)+phix*log(Y/Yss))+sigi*ei;
 pstar=epsilon/(epsilon-1)*M1/M2;
 M1=Y*mc+theta*Q(+1)*Pi(+1)^epsilon*M1(+1);
 M2=Y+theta*Q(+1)*Pi(+1)^(epsilon-1)*M2(+1);
 1=(1-theta)*pstar^(1-epsilon)+theta*Pi^(epsilon-1);
 Y=A*N/Delta;
 Delta=(1-theta)*pstar^(-epsilon)+theta*Pi^epsilon*Delta(-1);
 D=Y-w*N;
end;

resid;
steady;
check;
model_diagnostics;
shocks;
 var eA; stderr 1;
 var ei; stderr 1;
 @#if TANK
 var eT; stderr 1;
 @#endif
end;
stoch_simul(order=1,irf=121,nograph,nomoments,nocorr,nofunctions,noprint);
