close all
clear

titlename ='S1-IT2-N=380';
filename = 'IT2_smse_380.mat';
load(filename)

data=[];
data=cell(11,1);
    for ii=1:size(data,1)
        Bc{ii}=eachmse1(ii,:);
        Vc{ii}=eachmse2(ii,:);
        Vvc{ii}=eachmsecorss(ii,:);
        Mc{ii}=eachMSE(ii,:);
    end
%      data=vertcat(Bc,Vc,Mc);

data = vertcat(Bc,Vc,Vvc,Mc);

xlab = {'1','1.1','1.2','1.3','1.4','1.5', '1.6','1.7','1.8','1.9','2'}; 
%  xlab = {'1','1.1','1.3','1.5', '1.7','1.9','2'}; 

%       col=[102,255,255, 100];

col = [122,187,219,100;
    132,186,66,100;
    104,36,135,100;
    212,86,46,100];
   
col = col/255; 

fig_handle = figure; 

patch_handles = multiple_boxplot(data',xlab,{'${\rm MSEy}_0(\widehat{\theta}^{\rm rls}{E}(\widehat{\eta}_{\alpha}))-{\rm MSEy}_0(\widehat{\theta}^{\rm rls}(\widehat{\eta}_{\rm msey_0}))$','${\rm ExMSEy}_0^{\rm hp}(\widehat{\theta}^{\rm rls}(\widehat{\eta}_{\alpha}))$','${\rm ExMSEy}_0^{\rm c}(\widehat{\theta}^{\rm rls}(\widehat{\eta}_{\alpha}))$','${\rm MSEy_0}(\widehat{\theta}^{\rm rls}(\widehat{\eta}_{\alpha}))-{\rm MSEy}_0(\widehat{\theta}^{\rm rls}(\widehat{\eta}_{\rm msey_0}))$'},col');

hold on   
posi = 2:1.25:14.5;
line_handle = plot(posi,median(eachMSE,2),'-*b','DisplayName', 'Median of ${\rm MSEy_0}(\widehat{\theta}^{\rm rls}(\widehat{\eta}_{\alpha}))-{\rm MSEy}_0(\widehat{\theta}^{\rm rls}(\widehat{\eta}_{\rm msey_0}))$');
[m1,ind1]= min(median(eachMSE,2));
%      txt = num2str(alpha(ind1));
%     text(posi(ind1), m1, txt,'color','r');
text(posi(ind1),m1,'o','color','r')
title(titlename,'Interpreter','latex')
savedir = '/home/meng/Simulation_for_the_family';
saveFigureMultiFormat(fig_handle,titlename,savedir)
%set(gca, 'YScale', 'log');