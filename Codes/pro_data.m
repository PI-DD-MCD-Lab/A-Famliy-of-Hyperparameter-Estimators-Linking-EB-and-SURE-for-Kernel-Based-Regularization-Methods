clc
clear
data_length =8100;
% 
Ns = 100;
np = 20;
a_u =  [0,0.3,0.6];
MC = 100;



noise_V = unifrnd(0.5,3,[Ns,1]);%%the true coefficients are i.i.d. with mean zero and variance sigma\in[0.5,3] uniformly

Theta_true = [];
 SNR =[];


 for j = 1:Ns
      SNR(j) = 10;
      sig = sqrt(noise_V(j));
      theta_true = normrnd(0,sig,[np,1]);%产生100个20阶测试系统 脉冲响应iid
      Theta_true(:,j)= theta_true * (sqrt(10)/norm(theta_true));
 end

%%%%%%%%generate true system
%    order = 30;
  %  poleub = 0.95;
%    
%for j = 1:Ns
%    Sys = generate_linear_system_randomly(order,poleub);
%    Poleub(j) = abs(max(pole(Sys)));
%    System{j,:} = Sys;
%    system = Sys;

%    theta_true = calculating_impulse_by_difference_equation(system.f(2:end),system.b(2:end),1,1,np);   
%      
%    Theta_true(:,j)= theta_true * (sqrt(10)/norm(theta_true));

%  SNR(j) = 10;
     
%end


[Data,sigma_true] = generate_data(a_u, np, data_length, Ns, Theta_true, SNR, MC);

save('/home/meng/Simulation_for_the_family/data3its_RG.mat','Data','Theta_true','sigma_true','-v7.3')

