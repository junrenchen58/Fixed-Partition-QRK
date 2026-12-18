function plot_figure4(data,file)
% Display trial 1 with a common grayscale range and all-trial median curves.
images = cat(3,data.w.Xref,data.images(:,:,:,1));
limits = [min(data.w.Xref(:)) max(data.w.Xref(:))];
labels = {'Reference','Alg. 1 ($D=20$)','Alg. 2 ($D=20$)','Alg. 2 ($D=9840$)'};
f = figure('Visible','off','Units','points','Position',[30 40 810 491], ...
    'Color','w','MenuBar','none','ToolBar','none');
cleanup = onCleanup(@() close(f));
if isprop(f,'Theme'), f.Theme = 'light'; end
for i = 1:4
    ax = axes(f,'Units','points','Position',[10+200*(i-1) 269 190 190]);
    h = imagesc(ax,images(:,:,i),limits);
    h.Interpolation = 'nearest';
    colormap(ax,gray(256));
    axis(ax,'image');
    axis(ax,'off');
    t = title(ax,labels{i},'Interpreter','latex','FontSize',16.5, ...
        'FontWeight','normal','Visible','on','Color',[.085 .10 .12]);
    t.Units = 'normalized';
    t.Position = [.5 1.014 0];
    t.VerticalAlignment = 'bottom';
end

ax = axes(f,'Units','points','Position',[64 54 710 195]);
hold(ax,'on');
k = data.iterations;
E = data.medianError;
colors = [213 94 0;0 102 171;77 86 102]/255;
styles = {'-','--','-.'};
symbols = {'o','s','^'};
widths = [1.75 1.6 1.55];
sizes = [7.4 7.1 8.1];
lines = gobjects(1,3);
for j = 1:3
    lines(j) = plot(ax,k,E(:,j),'Color',colors(j,:),'LineStyle',styles{j}, ...
        'LineWidth',widths(j),'Marker',symbols{j},'MarkerIndices',[], ...
        'MarkerSize',sizes(j)-1.5,'MarkerFaceColor',colors(j,:));
end
% Stagger markers and draw them on top of overlapping curves.
first = [3800 13600 8600];
for j = 1:3
    idx = ismember(k,first(j):20000:k(end));
    scatter(ax,k(idx),E(idx,j),sizes(j)^2,colors(j,:),symbols{j}, ...
        'filled','MarkerEdgeColor','white','LineWidth',.55,'HandleVisibility','off');
end
set(ax,'XScale','linear','YScale','log','XLim',[0 200000],'YLim',[.14 1.065], ...
    'XTick',0:50000:200000,'YTick',[.15 .2 .3 .4 .5 .6 .8 1], ...
    'XTickLabel',{'$0$','$50\,000$','$100\,000$','$150\,000$','$200\,000$'}, ...
    'YTickLabel',{'$0.15$','$0.2$','$0.3$','$0.4$','$0.5$','$0.6$','$0.8$','$1$'}, ...
    'TickLabelInterpreter','latex','FontSize',14,'Color','w','Box','on', ...
    'XColor',[.13 .14 .16],'YColor',[.13 .14 .16],'TickDir','in','TickLength',[.008 .008], ...
    'LineWidth',.8,'XGrid','on','YGrid','on','GridColor',[.38 .42 .47], ...
    'GridAlpha',.17,'XMinorTick','off','YMinorTick','off','YMinorGrid','off');
ax.XAxis.Exponent = 0;
xlabel(ax,'Iteration $k$','Interpreter','latex','FontSize',16.5);
ylabel(ax,'$\|\mathbf{x}_k-\mathbf{x}_{\mathrm{ref}}\|_2^2/\|\mathbf{x}_{\mathrm{ref}}\|_2^2$', ...
    'Interpreter','latex','FontSize',16);
lg = legend(ax,lines,labels(2:4),'Interpreter','latex','Box','off','Location','northeast', ...
    'FontSize',14.5,'Orientation','horizontal','NumColumns',3);
lg.ItemTokenSize = [34 13];
exportgraphics(f,file,'ContentType','vector','Resolution',360, ...
    'BackgroundColor','white','Units','points','Padding',4);
embed_grayscale(file,images,limits);
end
