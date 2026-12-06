function saveFigureMultiFormat(fig_handle, filename, save_dir)
% 同时保存为 .fig 和图片格式
    
    if ~exist(save_dir, 'dir')
        mkdir(save_dir);
    end
    
    % 保存为 .fig 格式（完整图形信息）
    fig_file = fullfile(save_dir, [filename, '.fig']);
    savefig(fig_handle, fig_file);
    fprintf('已保存 .fig 文件: %s\n', fig_file);
    
       
    % 保存为 eps 格式（高质量矢量图）
    eps_file = fullfile(save_dir, [filename, '.eps']);
    print(fig_handle, eps_file, '-dpdf');
    fprintf('已保存 eps 文件: %s\n', eps_file);
end

