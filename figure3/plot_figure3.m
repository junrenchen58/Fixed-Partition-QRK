function plot_figure3(d,file)
%PLOT_FIGURE3 Joint success rates and empirical and predicted boundaries.
p = d.params;
fig = figure('Color','white','Visible','off','Units','inches', ...
    'Position',[.5 1 12.2 5.55],'NumberTitle','off','Name','QRK phase transition');
if isprop(fig,'Theme'), fig.Theme = 'light'; end
% One color for each attainable proportion, 0/100 through 100/100.
anchors = [255 255 255; 221 236 249; 161 203 231; 88 157 209; ...
    30 107 173; 8 49 107]/255;
map = interp1(linspace(0,1,size(anchors,1)),anchors,(0:p.numTrials)/p.numTrials);
colormap(fig,map);
layout = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for panel = 1:2
    ax = nexttile(layout);
    hold(ax,'on');
    if panel==1
        rows = p.panelA;
        x = p.mGrid;
        edges = [x(1)/2 2*x];   % half-spacing on the log scale
        ax.XScale = 'log';
        ticks = {'$1\,680$','$6\,720$','$26\,880$','$107\,520$','$430\,080$'};
        heading = '(a) $\beta=0.1$';
        xname = 'Number of measurements $m$';
        % The prediction uses integral population and corruption counts.
        % Evaluate it densely over the tested horizontal range only.
        mx = exp(linspace(log(x(1)),log(x(end)),241));
        cx = unique([x round(mx/10)*10]);
        [~,~,~,cy] = phase_prediction(cx,p.fixedBeta,p.D);
    else
        rows = p.panelB;
        x = p.betaGrid;
        half = (x(2)-x(1))/2;
        edges = [x(1)-half x+half];
        ticks = arrayfun(@(b) sprintf('$%.3f$',b),x,'UniformOutput',false);
        heading = '(b) $m=26880$';
        xname = 'Corruption rate $\beta$';
        k = round(x*p.fixedM);
        cx = unique([k round(linspace(k(1),k(end),241))])/p.fixedM;
        [~,~,~,cy] = phase_prediction(p.fixedM,cx,p.D);
    end
    % Vector rectangles put the 100-trial proportions directly into the
    % cells. Their corners are in data coordinates, including the log axis.
    colors = d.pSuccess(rows,:).';
    for j = 1:numel(x)
        for i = 1:numel(p.D)
            patch(ax,edges(j+[0 1 1 0]),p.D(i)+[-1 -1 1 1],colors(i,j), ...
                'FaceColor','flat','CDataMapping','scaled','EdgeColor','w', ...
                'LineWidth',0.75,'HandleVisibility','off');
        end
    end
    theory = plot(ax,cx,cy,'--','Color',[.98 .397 .035],'LineWidth',2.3);
    observed = plot(ax,x,d.empD50(rows),'o','LineStyle','none', ...
        'MarkerEdgeColor','k','MarkerFaceColor','w', ...
        'MarkerSize',8,'LineWidth',1.5);
    if panel==1, handles = [observed theory]; end
    set(ax,'Color','white','CLim',[0 1],'XLim',edges([1 end]), ...
        'XTick',x,'XTickLabel',ticks,'XTickLabelRotation',0,'XMinorTick','off', ...
        'YLim',[1 17],'YTick',p.D,'YDir','normal','YMinorTick','off', ...
        'TickLength',[0 0],'Box','on','LineWidth',.75,'Layer','top', ...
        'XColor',[.12 .14 .17],'YColor',[.12 .14 .17], ...
        'TickLabelInterpreter','latex','FontSize',14.5);
    title(ax,heading,'Interpreter','latex','FontSize',17,'FontWeight','normal');
    xlabel(ax,xname,'Interpreter','latex','FontSize',16.5);
    ylabel(ax,'Subsample size $D$','Interpreter','latex','FontSize',16.5);
end
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Ticks = 0:.2:1;
cb.TickLabelInterpreter = 'latex';
cb.FontSize = 14;
cb.Color = [.12 .14 .17];
cb.Label.String = 'Empirical success probability';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 15.5;
lg = legend(handles,{'Empirical $50\%$ boundary$\qquad$', ...
    '$\;$Prediction: $(m/D)\,\mathrm{P}(\mathrm{bad\ block})=\log 2$'}, ...
    'Interpreter','latex','FontSize',15,'Orientation','horizontal','Box','off');
lg.Layout.Tile = 'south';
lg.ItemTokenSize = [36 14];
% Draw the color scale with vector strips in the exported PDF.
drawnow;
pos = cb.Position;
outer = layout.OuterPosition;
cb.Visible = 'off';
drawnow;
layout.OuterPosition(3) = outer(3)+pos(1)-cb.Position(1);
barAxis = axes('Parent',fig,'Units','normalized','Position',pos, ...
    'YAxisLocation','right','XTick',[],'YTick',cb.Ticks, ...
    'XLim',[0 1],'YLim',[0 1],'TickLabelInterpreter','latex', ...
    'FontSize',cb.FontSize,'Box','on','LineWidth',.6,'Layer','top', ...
    'TickLength',[0 0],'XColor',cb.Color,'YColor',cb.Color);
ylabel(barAxis,cb.Label.String,'Interpreter','latex','FontSize',cb.Label.FontSize);
hold(barAxis,'on');
% Overlap the fills to prevent fine white seams in PDF viewers.
N = size(map,1);
for i = N:-1:1
    patch(barAxis,[0 1 1 0],[0 0 i i]/N,map(i,:),'EdgeColor','none');
end
exportgraphics(fig,file,'ContentType','vector','BackgroundColor','white', ...
    'Units','points','Padding',5);
close(fig);
end
