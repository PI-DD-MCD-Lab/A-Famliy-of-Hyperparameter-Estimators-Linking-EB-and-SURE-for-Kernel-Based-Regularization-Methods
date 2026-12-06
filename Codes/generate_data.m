function [data,sigma_true]= generate_data(a_u, np, data_length, Ns, Theta_true,SNR, MC)
%100个FIR模型随机产生，用于每个系统的输入都是由高斯白噪声经由二阶传递函数过滤而得
% 由于每次产生的高斯白噪声都不一样，因此每个系统的输入数据不是完全一样的
% 对于每个测试系统的信噪比是[1,10]均匀分布数
for i = 1:length(a_u)
    
    a = a_u(i);
   
    for j = 1:Ns
       
        u = normrnd(0,1,[data_length,1]);%高斯白噪声
        
        ns = data_length - np;
        
        [Phi,u_f,Cn(j)] = general_phi(u,a,np,ns);
        
        %sigma_true = 1;
        
        sigma_true(i,j) =var(Phi * Theta_true(:,j))/ SNR(j);
        
       
 %       u_f = sqrt(c)*u_f;
 %       Phi = sqrt(c)*Phi;
 %         sigma_true(j) = var(Phi * Theta_true(:,j))/SNR(j);%每个测试系统的加在输出上的噪声方差
        
        for k = 1 :MC %每次重复实验时，只取不同的噪声的样本，其它都一样
            y = Phi*Theta_true(:,j) + normrnd(0,sqrt(sigma_true(i,j)),[ns,1]);
            data{1,i}{1,j}{1,k} = iddata(y,u_f(end-ns+1:end));
        end
     end
end
function [Phi,u_f, Cn]=general_phi(u,a,np,ns)

B = 1;
A= [1,-2*a, a^2];
u_f = filter(B,A,u); %两个不同的输入

    %产生Phi
for j = 1 : np
    Phi(:,j) = u_f(end - ns - j + 1 : end - j);%non_window
end

Cn = cond(Phi'*Phi);

    







