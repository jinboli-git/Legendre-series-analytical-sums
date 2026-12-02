clear
close all
clc

tklength = 0.02;
fontsize = 8;
ra = 0.6;
cmp = [0, 114, 178; 213, 94, 0] / 255;
fREs = @(xcal, xref) log10(abs(xcal ./ xref - 1));
%%
load Verify.mat
num = size(Tana, 1);
resultAnaly = [Sana; Tana];
resultRef = [Ssum; Tsum];
REs = fREs(resultAnaly, resultRef);
[maxVal, ~, meanVal] = sta_miss(REs');
ind = [2, 5, 6, 12, 16, 18, 19, 20, 21, 22, 23, 24, 33, 35, 36];
resultAnaly = resultAnaly(ind, :);
resultRef = resultRef(ind, :);
fig = figure;
set(fig, "Units", "centimeters", "Position", [1, 1, 13.5, 17]);
td = tiledlayout(5, 3,  "Padding", "tight", "TileSpacing", "tight", Parent=fig);
tit = {'$S_1^0$', '$S_1^1$', '$S_1^2$', '$S_2^0$', '$S_2^1$', '$S_2^2$',...
       '$T_{1,0}^0$', '$T_{1,-1}^0$', '$T_{1,1}^0$', '$T_{1,-1}^1$', ...
       '$T_{1,0}^1$', '$T_{1,-1}^2$', '$T_{1,0}^2$', '$T_{2,0}^1$', ...
       '$T_{2,-1}^1$', '$T_{2,0}^2$', '$T_{2,1}^2$', '$T_{2,-1}^2$', ... 
       '$T_{2,2}^2$', '$T_{2,-3}^3$', '$T_{2,-2}^3$', '$T_{2,-1}^3$', ...
       '$T_{2,0}^3$', '$T_{2,1}^3$', '$T_{2,2}^3$', '$T_{2,0}^0$', ...
       '$T_{2,-1}^0$', '$T_{2,-2}^0$', '$T_{2,1}^0$', '$T_{2,2}^0$', ...
        '$T_{3,0}^1$', '$T_{3,-1}^1$', '$T_{3,0}^2$', '$T_{3,1}^2$', ...
        '$T_{3,-1}^2$', '$T_{3,-2}^2$'};
tit = tit(ind);
for i = 1 : length(ind)
        l1 = resultRef(i, :);
        l2 = resultAnaly(i, :);
        nexttile
        plot(x, l1(:), 'LineWidth', 2.5, Color=cmp(2, :) + (1 - cmp(2, :)) * ra)
        hold on
        plot(x, l2(:), 'LineWidth', 0.6, Color=cmp(1, :));
        set(gca, 'box', 'off', 'XTick', -1:0.5:1, 'TickDir', 'out', 'TickLength', [tklength, tklength], 'FontSize', fontsize);    
        title(tit{i}, FontSize=fontsize, Interpreter="latex");
        if ~ismember(i, [13, 14, 15])
            set(gca, "XTickLabel", []); 
            if i == 1
                leg = legend('Numerical', 'Analytical', FontSize=fontsize, box='off', Location='northwest');
                leg.ItemTokenSize = [10, 5];
            end
        end
    xlabel(td, '\it x', fontsize = fontsize);
    ylabel(td, 'Sums of series', fontsize = fontsize);
end

exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), '..', 'figures', 'verify.pdf'));
%% errors
REs(isinf(REs)) = -16;
fig = figure;
set(fig, "Units", "centimeters", "Position", [1, 1, 13.5, 17]);
td = tiledlayout(5, 3,  "Padding", "tight", "TileSpacing", "tight", Parent=fig);
for i = 1 : length(ind)
        l1 = REs(ind(i), :);
        nexttile
        grid on
        plot(x, l1(:), 'LineWidth', 0.6, Color=cmp(1, :));
        set(gca, 'box', 'off', 'XTick', -1:0.5:1, 'TickDir', 'out', 'TickLength', [tklength, tklength], 'FontSize', fontsize);
        title(tit{i}, FontSize=fontsize, Interpreter="latex");
        if ~ismember(i, [13, 14, 15])
            set(gca, "XTickLabel", []); 
        end
    xlabel(td, '\it x', fontsize = fontsize);
    ylabel(td, 'lg(RE)', fontsize = fontsize);
end
exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), '..', 'figures', 'verify_RE.pdf'));
%%
load Verify_UjVj.mat
resultAnaly = [Ujana; Vjana];
resultRef = [Ujsum; Vjsum];
fig = figure;
td = tiledlayout(2, 3,  "Padding", "tight", "TileSpacing", "tight", Parent=fig);
set(fig, "Units", "centimeters", "Position", [1, 1, 13.5, 8]);
for i = 1 : 6
        l1 = resultRef(i, :);
        l2 = resultAnaly(i, :);
        nexttile
        plot(x, l1(:), 'LineWidth', 2.5, Color=cmp(2, :) + (1 - cmp(2, :)) * ra)
        hold on
        plot(x, l2(:), 'LineWidth', 0.6, Color=cmp(1, :));
        set(gca, 'box', 'off', 'XTick', -1:0.5:1, 'TickDir', 'out', 'TickLength', [tklength, tklength], 'FontSize', fontsize);    
        % title(tit{i}, FontSize=fontsize, Interpreter="latex");
        if ~ismember(i, [13, 14, 15])
            set(gca, "XTickLabel", []); 
            if i == 1
                leg = legend('Numerical', 'Analytical', FontSize=fontsize, box='off', Location='northwest');
                leg.ItemTokenSize = [10, 5];
            end
        end
    xlabel(td, '\it x', fontsize = fontsize);
    ylabel(td, 'Sums of series', fontsize = fontsize);
end
exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), '..', 'figures', 'verify_UjVj.pdf'));