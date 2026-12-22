function fig = plot_frac_net(example,mode,faceAlpha,edgeWidth,spacing)

if nargin < 1 || isempty(example), example = 5; end
if nargin < 2 || isempty(mode), mode = 'geometry'; end
if nargin < 3 || isempty(faceAlpha), faceAlpha = 0.45; end
if nargin < 4 || isempty(edgeWidth), edgeWidth = 0.30; end
if nargin < 5 || isempty(spacing), spacing = 1; end
validateattributes(faceAlpha,{'numeric'},{'scalar','real','finite','>=',0,'<=',1});
validateattributes(edgeWidth,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(spacing,{'numeric'},{'scalar','real','finite'});
folder = fileparts(mfilename('fullpath'));
numbers = [5 6 9 11 12 13 14 15];
keys = {'geometry','intersections','topology'};
labels = {'Fracture faces','Intersection traces','Topology at disc centers'};
if isstring(example) && isscalar(example), example = char(example); end
overview = ischar(example) && strcmpi(example,'all');
if ~overview && ~(isnumeric(example) && isscalar(example) && ismember(example,numbers))
    error('Choose 5, 6, 9, 11, 12, 13, 14, 15 or ''all''.');
end
if strcmpi(mode,'panels')
    if overview || example ~= 11
        error('Use plot_frac_net(11,''panels'') for the spacing experiment.');
    end
    fig = showPanels(readCase(folder,11));
    return
end
mode = validatestring(mode,keys);
whichMode = find(strcmp(mode,keys),1);
if ~overview
    first = find(numbers == example,1);
    S = readCase(folder,example);
    if example == 11, spacingIndex(S,spacing); end
end
fig = figure('Name','Fracture networks | Supporting data','NumberTitle','off',...
    'Color','w','Units','normalized','Position',[.06 .10 .88 .79]);
if overview
    for j = 1:numel(numbers)
        D = selectStage(readCase(folder,numbers(j)),spacing);
        ax = subplot(2,4,j,'Parent',fig);
        drawCase(ax,D,whichMode,true,faceAlpha,edgeWidth);
    end
    rotate3d(fig,'on');
    return
end
choices = arrayfun(@(x) sprintf('Fig. %d',x),numbers,'UniformOutput',false);
caseMenu = uicontrol(fig,'Style','popupmenu','Units','normalized',...
    'Position',[.025 .924 .14 .055],'String',choices,'Value',first,...
    'FontSize',11,'BackgroundColor','w','Callback',@switchCase);
viewMenu = uicontrol(fig,'Style','popupmenu','Units','normalized',...
    'Position',[.18 .924 .26 .055],'String',labels,'Value',whichMode,...
    'FontSize',11,'BackgroundColor','w','Callback',@switchView);
spaceMenu = uicontrol(fig,'Style','popupmenu','Units','normalized',...
    'Position',[.46 .924 .135 .055],'String',{'s'},'Visible','off',...
    'FontSize',11,'BackgroundColor','w','Callback',@switchSpacing);
panelButton = uicontrol(fig,'Style','pushbutton','Units','normalized',...
    'Position',[.61 .934 .18 .046],'String','Fig. 11(a,b)','Visible','off',...
    'FontSize',10,'Callback',@openPanels);
uicontrol(fig,'Style','pushbutton','Units','normalized',...
    'Position',[.82 .934 .15 .046],'String','Reset view','FontSize',10,...
    'Callback',@resetView);
mainAx = axes('Parent',fig,'Units','normalized','Position',[.08 .10 .84 .70]);
configureCase();
rotate3d(fig,'on');

    function configureCase()
        if S.figure_number == 11
            items = arrayfun(@(x) sprintf('s = %.2f',x),S.spacing(:),'UniformOutput',false);
            set(spaceMenu,'String',items,'Value',spacingIndex(S,spacing),'Visible','on');
            set(panelButton,'Visible','on');
        else
            set(spaceMenu,'Visible','off');
            set(panelButton,'Visible','off');
        end
        refreshCase(false);
    end

    function refreshCase(keepAngle)
        if keepAngle, [az,el] = view(mainAx); end
        cla(mainAx,'reset');
        drawCase(mainAx,selectStage(S,spacing),get(viewMenu,'Value'),false,faceAlpha,edgeWidth);
        if keepAngle, view(mainAx,az,el); end
    end

    function switchCase(~,~)
        S = readCase(folder,numbers(get(caseMenu,'Value')));
        configureCase();
    end

    function switchSpacing(~,~)
        spacing = S.spacing(get(spaceMenu,'Value'));
        refreshCase(true);
    end

    function openPanels(~,~)
        showPanels(S);
    end

    function switchView(~,~)
        refreshCase(true);
    end

    function resetView(~,~)
        refreshCase(false);
    end
end

function S = readCase(folder,num)
p = fullfile(folder,sprintf('frac_net_fig%d.mat',num));
if exist(p,'file') ~= 2
    error('Missing %s. Keep all eight MAT files with plot_frac_net.m.',p);
end
S = load(p);
ids = [5 6 9 11 12 13 14 15];
counts = [1477 219 788 788 92 123 160 3030];
n = counts(ids==num);
if S.figure_number ~= num || size(S.centers,1) ~= n || ...
        ~isequal(size(S.adjacency),[n n]) || numel(S.polygons) ~= n || ...
        (num == 11 && (~isfield(S,'stage') || numel(S.stage) ~= 8)) || ...
        (num == 14 && (~isfield(S,'analysis_node_id') || numel(S.analysis_node_id) ~= 119)) || ...
        (num == 15 && (~isfield(S,'analysis_node_id') || numel(S.analysis_node_id) ~= 1622))
    error('plot_frac_net:DataMismatch',...
        'Fig. %d data do not match this release. Extract all files to a new folder.',num);
end
end

function idx = spacingIndex(S,s)
idx = find(abs(S.spacing-s)<1e-8,1);
if isempty(idx)
    error('Fig. 11 spacing must be one of %s.',mat2str(S.spacing(:).'));
end
end

function S = selectStage(S,s)
if S.figure_number ~= 11, return; end
T = S.stage(spacingIndex(S,s));
S.s = T.s;
S.centers = T.centers;
S.polygons = T.polygons;
S.edge_nodes = T.edge_nodes;
S.adjacency = T.adjacency;
S.intersection_segments = T.intersection_segments;
S.between_groups = T.between_groups;
S.max_rsg = T.max_rsg;
S.k = T.k;
end

function drawCase(ax,S,whichMode,small,faceAlpha,edgeWidth)
blue = [0.0078 0.4431 0.7294];
scale = S.metres_per_unit;
n = size(S.centers,1);
m = size(S.edge_nodes,1);
hold(ax,'on');
if whichMode == 3
    xyz = S.centers * scale;
    ends = [xyz(S.edge_nodes(:,1),:), xyz(S.edge_nodes(:,2),:)];
    drawLines(ax,ends,[.43 .53 .63],.65);
    scatter3(ax,xyz(:,1),xyz(:,2),xyz(:,3),18,blue,'filled',...
        'MarkerFaceColor',blue,'MarkerEdgeColor',blue);
else
    faces = S.polygons;
    counts = cellfun(@(p) size(p,1),faces);
    V = vertcat(faces{:}) * scale;
    F = nan(n,max(counts));
    offset = 0;
    for i = 1:n
        F(i,1:counts(i)) = offset + (1:counts(i));
        offset = offset + counts(i);
    end
    if whichMode == 1
        patch('Parent',ax,'Faces',F,'Vertices',V,...
            'FaceColor',blue,...
            'FaceAlpha',faceAlpha,'EdgeColor',[.10 .20 .26],'EdgeAlpha',.48,...
            'LineWidth',edgeWidth,'Clipping','on');
    else
        patch('Parent',ax,'Faces',F,'Vertices',V,'FaceColor',[.31 .63 .83],...
            'FaceAlpha',.105,'EdgeColor',[.25 .40 .55],'EdgeAlpha',.18,...
            'LineWidth',.3,'Clipping','on');
        drawLines(ax,S.intersection_segments * scale,[.88 .32 .055],1.35);
    end
end
hold(ax,'off');
axis(ax,'normal');
axis(ax,'auto');
if S.figure_number == 5, view(ax,-18,19); else, view(ax,-36,22); end
set(ax,'FontName','Times New Roman','FontSize',16,'Box','on','GridAlpha',.16,...
    'XColor',[.18 .26 .32],'YColor',[.18 .26 .32],'ZColor',[.18 .26 .32],...
    'Projection','orthographic','Clipping','on',...
    'ClippingStyle','3dbox');
grid(ax,'on');
axis(ax,'equal');
if isfield(S,'display_bounds')
    b = S.display_bounds * scale;
else
    v = vertcat(S.polygons{:}) * scale;
    b = [min(v,[],1),max(v,[],1)];
end
xlim(ax,b([1 4])); ylim(ax,b([2 5])); zlim(ax,b([3 6]));
axis(ax,'vis3d');
xlabel(ax,'X (m)'); ylabel(ax,'Y (m)'); zlabel(ax,'Z (m)');
t = sprintf('Fig. %d',S.figure_number);
if S.figure_number == 11
    t = sprintf('%s   (s = %.2f)',t,S.s);
end

if small
    set(ax,'FontSize',12);
    title(ax,{t,sprintf('%d fractures, %d edges',n,m)},'FontSize',15);
else
    heading = sprintf('%s    |    %d fractures    |    %d intersections',t,n,m);
    if S.figure_number == 11
        status = 'Cluster number unresolved';
        if isfinite(S.k), status = sprintf('%d clusters',S.k); end
        heading = {heading,sprintf('%d between groups    |    Maximum RSG = %.4f    |    %s',...
            S.between_groups,S.max_rsg,status)};
    end
    title(ax,heading,'FontSize',15,'Color',[.09 .20 .31]);
end
end

function drawLines(ax,E,rgb,w)
blank = nan(size(E,1),1);
X = [E(:,1),E(:,4),blank].';
Y = [E(:,2),E(:,5),blank].';
Z = [E(:,3),E(:,6),blank].';
plot3(ax,X(:),Y(:),Z(:),'-','Color',rgb,'LineWidth',w,'Clipping','on');
end

function fig = showPanels(S)
fig = figure('Name','Fig. 11 | Spacing experiment','NumberTitle','off',...
    'Color','w','Units','normalized','Position',[.13 .055 .72 .86]);
blue = [.075 .34 .56]; red = [.73 .26 .12]; grey = [.37 .43 .49];
palette = [blue;0 .45 .40;.87 .50 .09;.51 .29 .62];
a = axes('Parent',fig,'Position',[.10 .796 .81 .147]);
s = S.spacing(:);
p = semilogy(a,s,[S.stage.max_rsg].','-s','Color',red,...
    'MarkerFaceColor','w','LineWidth',1.4);
hold(a,'on');
q = semilogy(a,s,[S.stage.rsg4].','-o','Color',blue,...
    'MarkerFaceColor',blue,'LineWidth',1.3);
r = semilogy(a,[0 1],[1 1],'--','Color',grey);
set(a,'XDir','reverse','XLim',[-.02 1.02],'XTick',sort(s),...
    'YLim',[.02 22],'YTick',[.03 .1 .3 1 3 10],'YMinorTick','off','Box','on');
ylabel(a,'Relative spectral gap');
xlabel(a,'Spacing factor s');
title(a,'(a)  Relative spectral gaps at eight spacings');
legend(a,[p q r],{'Maximum RSG','RSG_{4}','Threshold'},...
    'Location','northeast','Orientation','horizontal','Box','off');
annotation(fig,'textbox',[.055 .673 .90 .045],'String',...
    '(b)  Modes 2-4 ordered by mode 2, cluster assignments and fracture centers',...
    'EdgeColor','none','HorizontalAlignment','center','FontWeight','bold');
cmap = [.06 .28 .49;.35 .64 .81;.985 .982 .969;.95 .61 .43;.65 .18 .10];
for j = 1:numel(S.panel_b_index)
    T = S.stage(S.panel_b_index(j));
    ord = T.order(:); n = numel(ord);
    z = T.modes(ord,:).';
    lo = min(z(:)); hi = max(z(:));
    y = .539 - (j-1)*.154;
    pos = [.105 y .492 .087];
    a = axes('Parent',fig,'Position',pos);
    imagesc(a,[1 n],[1 3],z,[lo hi]);
    colormap(a,interp1([lo lo/2 0 hi/2 hi],cmap,linspace(lo,hi,1025)));
    set(a,'YTick',1:3,'YTickLabel',{'u_{2}','u_{3}','u_{4}'},...
        'XTick',[1 200 400 600 n],'YDir','reverse','FontSize',15,...
        'XLim',[.5 n+.5],'YLim',[.5 3.5],'TickDir','out','Box','on');
    ylabel(a,sprintf('s = %.2f',T.s),'FontWeight','bold');
    if j == 4, xlabel(a,'Fracture rank in ascending order of u_{2}'); end
    cb = colorbar(a,'eastoutside');
    set(cb,'Units','normalized','Position',[.612 y .012 .087],...
        'Ticks',[lo 0 hi],'TickLabels',{sprintf('%.4f',lo),'0',sprintf('%.4f',hi)},...
        'FontSize',12);
    set(a,'Position',pos);
    if isnan(T.k)
        rgb = repmat(grey,n,1);
        label = 'Unresolved';
    else
        colors = palette;
        if T.k == 2, colors = [.61 .70 .76;red]; end
        rgb = colors(T.cluster,:);
        label = sprintf('%d clusters',T.k);
        strip = axes('Parent',fig,'Position',[pos(1) y+pos(4)+.005 pos(3) .010]);
        image(strip,reshape(rgb(ord,:),[1 n 3]));
        axis(strip,'off');
    end
    b = axes('Parent',fig,'Position',[.740 y-.009 .211 .115]);
    marker = 6*ones(n,1);
    if T.k == 2, marker(T.cluster==2) = 17; end
    scatter(b,T.centers(:,1),T.centers(:,2),marker,rgb,'filled');
    axis(b,'equal');
    set(b,'XLim',[0 200],'YLim',[0 200],'XTick',[0 100 200],...
        'YTick',[0 100 200],'FontSize',12,'Box','on');
    ylabel(b,'Y (m)');
    if j == 4, xlabel(b,'X (m)'); end
    title(b,label,'FontSize',12);
end
end
