function t=KS_prediction(sim,p,b)
% 样本外检验，K在程序中是期末资本，回归对应讲义的K_{t+1}。
idx=(p.T+1:p.T+p.ntrain+p.ntest)';
k=log(sim.K(idx-1)); knext=log(sim.K(idx)); z=log(sim.A(idx));
X=[ones(size(k)),k,z]; train=1:p.ntrain; test=p.ntrain+(1:p.ntest);
t.coef=X(train,:)\knext(train);
t.actual=sim.K(idx(test)); t.one_step=exp(X(test,:)*t.coef);
% 递归预测只使用初始资本、实现的TFP路径及训练样本系数。
prev=k(test(1)); t.recursive=zeros(p.ntest,1);
for j=1:p.ntest
    prev=t.coef(1)+t.coef(2)*prev+t.coef(3)*z(test(j));
    t.recursive(j)=exp(prev);
end
t.r2=1-sum((knext(test)-X(test,:)*t.coef).^2)/sum((knext(test)-mean(knext(test))).^2);
t.rmse=100*sqrt(mean(((t.one_step-t.actual)/b.K).^2));
t.rmse_recursive=100*sqrt(mean(((t.recursive-t.actual)/b.K).^2));
t.max_recursive=100*max(abs(t.recursive-t.actual))/b.K;
t.std_capital=100*std(t.actual)/b.K;
t.relative_rmse=t.rmse_recursive/t.std_capital;
t.shocks_sample=sim.A(idx(test));
fprintf('样本外R2=%.9f；一步RMSE=%.6f%%；递归RMSE=%.6f%%；相对标准差=%.4f\n',t.r2,t.rmse,t.rmse_recursive,t.relative_rmse);
end
