clear
close all
clc

tklength = 0.02;
fontsize = 8;
ra = 0.6;
cmp = [0, 114, 178; 213, 94, 0] / 255;
fREs = @(xcal, xref) log10(abs(xcal ./ xref - 1));
%%
load Verify_Sim.mat
num = size(Sana, 1);
resultCal = Sana;
resultRef = Ssum;
REs = fREs(resultCal, resultRef);
AEs = abs(resultCal - resultRef);
REs(isinf(REs)) = -16;
[maxVal, ~, meanVal] = sta_miss(REs');

fig = figure;
set(fig, "Units", "centimeters", "Position", [1, 1, 13.5, 14]);
td = tiledlayout(4, 3,  "Padding", "tight", "TileSpacing", "tight", Parent=fig);
tit = {'$S_1^0$', '$S_1^1$', '$S_1^2$', '$S_2^0$', '$S_2^1$', '$S_2^2$',...
    '$S_1^0$', '$S_1^1$', '$S_1^2$', '$S_2^0$', '$S_2^1$', '$S_2^2$'};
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
            set(gca, 'YTick', [0, 1, 2]);
        end
        if i == 3
            set(gca, 'YTick', -2 : 4 : 10);
            ylim([-2, 10]);
        end
        if i == 1 || i == 4
            ylabel('Value', fontsize = fontsize);
        end
    else
        l1 = REs(i, :);
        nexttile
        plot(x, l1(:), 'LineWidth', 0.6, Color=cmp(1, :));
        title(tit{i}, FontSize=fontsize, Interpreter="latex");
        if ~ismember(j, [10, 11, 12])
            set(gca, "XTickLabel", []);
        end
        if i == 3
            set(gca, 'YTick', [-16, -15.5, -15])
        end
        if  i == 1 || i == 4
            ylabel('lg(RE)', fontsize = fontsize);
        end
        if i == 1
            yticks(-16 : 0.4 : -15.2);
        end
        if i == 2
            yticks(-16 : 0.4 : -15.2);
            ylim([-16, -15.2]);
        end
        if i == 4
            yticks(-16 : 0.5 : -15);
            ylim([-16, -15]);
        end
        if i == 5
            yticks(-16 : 1 : -14);
            ylim([-16, -14]);
        end
        if i == 6
            yticks(-16 : 1 : -14);
            ylim([-16, -14]);
        end
    end
    set(gca, 'box', 'off', 'XTick', -1:0.5:1, 'TickDir', 'out', 'TickLength', [tklength, tklength], 'FontSize', fontsize);
    xlabel(td, '\it x', fontsize = fontsize);
end

exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), '..', 'figures', 'verify_Sim.pdf'));
