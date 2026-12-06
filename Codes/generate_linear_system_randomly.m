function [system,pole_max] = generate_linear_system_randomly(order,ploleub,fs_index)
% Randomly generate a stable lienar system
% the argument 'order' is the needed order of the system
if nargin < 3 || strcmp(fs_index,'fast')

        pole_max = 2; % pole check
        value = 1;
        while pole_max > ploleub || value > 1e6
            bw = inf;
            while isinf(bw)||isnan(bw) % finite bandwidth of generated system
                mc = rss(order,1,1); %single input and single output system of order "order"
                bw = bandwidth(mc);
            end
            f = bw*3*2*pi;
            md = c2d(mc,1/f,'zoh');
            md.d = 0;
            system = idpoly(md);
            pole_max = max(abs(pole(system)));
            value = max(abs([system.f system.b]));
        end
        
elseif strcmp(fs_index,'slow')
        
        pole_max = 0.5; % pole check
        value = 1;
        while pole_max < ploleub || pole_max > 1 - eps || value > 1e6
            bw = inf;
            while isinf(bw)||isnan(bw) % finite bandwidth of generated system
                mc = rss(order,1,1);
                bw = bandwidth(mc);
            end
            f = bw*3*2*pi;
            md = c2d(mc,1/f,'zoh');
            md.d = 0;
            system = idpoly(md);
            pole_max = max(abs(pole(system)));
            value = max(abs([system.f system.b]));
        end
end

