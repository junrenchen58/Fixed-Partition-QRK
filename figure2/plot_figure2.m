function plot_figure2(data,file)
%PLOT_FIGURE2 Plot pointwise medians. The time panel compares four block sizes.
k = data.iterations;
E = data.medianError;
times = data.medianSeconds;
check = data.checkpoints+1;

labels = {'Alg. 1 ($D=8$)', 'Alg. 2 ($D=8$, with replacement)', ...
    'Alg. 2 ($D=8$)', 'Alg. 2 ($D=80$)', 'Alg. 2 ($D=800$)', 'Alg. 2 ($D=10000$)'};
colors = [213 94 0; 142 76 164; 0 102 171; 0 139 107; 195 52 95; 59 68 82]/255;
styles = {'-','--','-','--','-.','-'};
markers = {'o','s','^','d','v','p'};
sizes = [7.1 7 7.9 7.5 7.9 10];
widths = [1.6 1.35 1.6 1.4 1.4 1.35];
fig = figure('Visible','off','Color','white','Units','inches', ...
    'Position',[0.5 1 11.6 5.35]);
if isprop(fig,'Theme'), fig.Theme = 'light'; end
tiles = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
panels = {'(a) Error vs. iteration','(b) Error vs. runtime'};
legLines = gobjects(1,6);
for panel = 1:2
    ax = nexttile(tiles);
    hold(ax,'on');
    if panel==1
        configs = [6 4 5 3 2 1];
    else
        configs = 3:6;
    end
    for c = configs
        if panel==1
            x = k;
            y = E(:,c);
        else
            x = times(:,c);
            y = E(check,c);
        end
        h = plot(ax,x,y,'Color',colors(c,:),'LineStyle',styles{c}, ...
            'LineWidth',widths(c),'Marker',markers{c},'MarkerSize',sizes(c)-1.8, ...
            'MarkerFaceColor',colors(c,:),'MarkerIndices',[],'DisplayName',labels{c});
        if panel==1, legLines(c) = h; end
    end
    % Add staggered markers above overlapping curves.
    for c = configs
        if panel==1
            idx = 1+(625+1250*(c-1):7500:k(end));
            mx = k(idx);
            my = E(idx,c);
        else
            idx = 1+(20+14*(c-3):75:numel(check)-1);
            mx = times(idx,c);
            my = E(check(idx),c);
        end
        scatter(ax,mx,my,sizes(c)^2,colors(c,:),markers{c}, ...
            'filled','MarkerEdgeColor','white','LineWidth',0.45,'HandleVisibility','off');
    end
    set(ax,'XScale','linear','YScale','log','YLim',[1e-14 2.5], ...
        'YTick',10.^(-14:2:0),'YMinorTick','off','YMinorGrid','off', ...
        'TickLabelInterpreter','latex','FontSize',13,'Color','w', ...
        'XColor',[.13 .14 .16],'YColor',[.13 .14 .16],'TickDir','in', ...
        'Box','on','LineWidth',0.8,'XGrid','on','YGrid','on', ...
        'GridColor',[.38 .42 .47],'GridAlpha',0.17);
    title(ax,panels{panel},'Interpreter','latex','FontSize',15.5,'FontWeight','normal');
    ax.XAxis.Exponent = 0;
    if panel==1
        xlim(ax,[0 k(end)]);
        xticks(ax,0:5000:k(end));
        xticklabels(ax,{'$0$','$5\,000$','$10\,000$','$15\,000$','$20\,000$','$25\,000$','$30\,000$'});
        xlabel(ax,'Iteration $k$','Interpreter','latex','FontSize',16);
        ylabel(ax,'$\|\mathbf{x}_k-\mathbf{x}^{\star}\|_2^2$', ...
            'Interpreter','latex','FontSize',17);
    else
        % A narrow left margin leaves the fast curves clear of the spine.
        xmax = max(times(end,configs));
        xlim(ax,[-0.023 1.035]*xmax);
        xlabel(ax,'Runtime (s)','Interpreter','latex','FontSize',16);
    end
end
lg = legend(legLines,labels,'Interpreter','latex','NumColumns',3, ...
    'Orientation','horizontal','Box','off','FontSize',13.5);
lg.Layout.Tile = 'north';
lg.ItemTokenSize = [36 14];
exportgraphics(fig,file,'ContentType','vector','BackgroundColor','white', ...
    'Units','points','Padding',5);
close(fig);
end
