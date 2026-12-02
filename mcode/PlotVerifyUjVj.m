clear
close all
clc

tklength = 0.02;
fontsize = 8;
ra = 0.6;
cmp = [0, 114, 178; 213, 94, 0] / 255;
fREs = @(xcal, xref) log10(abs(xcal ./ xref - 1));
%%
load Verify_UjVj.mat
num = size(Ujana, 1) * 2;
resultCal = [Ujana; Vjana];
resultRef = [Ujsum; Vjsum];
REs = fREs(resultCal, resultRef);
AEs = abs(resultCal - resultRef);
REs(isinf(REs)) = -16;
[maxVal, ~, meanVal] = sta_miss(REs');

fig = figure;
set(fig, "Units", "centimeters", "Position", [1, 1, 13.5, 14]);
td = tiledlayout(4, 3,  "Padding", "tight", "TileSpacing", "tight", Parent=fig);
tit = {'$U_4$', '$U_5$', '$U_6$', '$V_4$', '$V_5$', '$V_6$',...
    '$U_4$', '$U_5$', '$U_6$', '$V_4$', '$V_5$', '$V_6$'};
for j = 1 : num * 2
    i = mod(j - 1, 6) + 1;
    if j <= num
        l1 = resultRef(i, :);
        l2 = resultCal(i, :);
        nexttile
        plot(x, l1(:), 'LineWidth', 2.5, Color=cmp(2, :) + (1 - cmp(2, :)) * ra)
        hold on
        plot(x, l2(:), 'LineWidth', 0.6, Color=cmp(1, :));
        title(tit{i}, FontSize=fontsize, Interpreter="latex");
        set(gca, "XTickLabel", []);
        if i == 1
            leg = legend('Reference', 'Analytical', FontSize=fontsize, box='off', Location='northwest');
            leg.ItemTokenSize = [10, 5];
        end
        if i == 1 || i == 4
            ylabel('Value', fontsize = fontsize);
        end
        if j == 4
            ylim([0.45, 0.55]);
        end
        if j == 5
            ylim([0.48, 0.52]);
            yticks(0.48:0.02:0.52);
        end
        if j == 6
            ylim([0.49, 0.51]);
            yticks(0.49:0.01:0.51);
        end
    else
        l1 = REs(i, :);
        nexttile
        plot(x, l1(:), 'LineWidth', 0.6, Color=cmp(1, :));
        title(tit{i}, FontSize=fontsize, Interpreter="latex");
        if ~ismember(j, [10, 11, 12])
            set(gca, "XTickLabel", []);
        end
        if  i == 1 || i == 4
            ylabel('lg(RE)', fontsize = fontsize);
        end
        if i == 1
            ylim([-16, -14]);
            yticks(-16:1:-14);
        end
    end
    set(gca, 'box', 'off', 'XTick', -1:0.5:1, 'TickDir', 'out', 'TickLength', [tklength, tklength], 'FontSize', fontsize);
    xlabel(td, '\it x', fontsize = fontsize);
end

exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), '..', 'figures', 'verify_UjVj.pdf'));
