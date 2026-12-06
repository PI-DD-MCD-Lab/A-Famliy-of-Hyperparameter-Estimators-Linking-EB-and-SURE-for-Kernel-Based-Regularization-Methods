
clear
% % clc
% data_path = '/mnt/sdc/Zhangmeng/fix_dr_TC_kernel/a=0.8_fixed dr=0.9/data.mat';
% 
% 
% % addpath([path '/RG_Rels'])
% 

% load(data_path)

load('data3its_RG.mat')


kernel = 'RG';


np = 20; % 改Kernel要注意这个参数个数
NonZ = 'nonwin';
MC = 100;


whichexp = [1,100];
for p = [0,1,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,2]
     for whichinput =2      
        for N = [80,140,380]  %数据量
            krlsrg_tc(Data,Theta_true,sigma_true,whichinput,N,whichexp, NonZ,np,kernel,p,MC);
        end
     end
end
