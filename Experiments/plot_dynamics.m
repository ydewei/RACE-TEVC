function plot_dynamics(problems,varargin)
%PLOT_DYNAMICS  Behavior allocation, regions and critical constraints of RACE
%
%   plot_dynamics({'LIRCMOP7','MW11','DASCMOP7'})
%
%   Uses the traces stored by RACE in the main experiment
%   (Results/default/Data/RACE). For every problem one column is drawn:
%     row 1  mean behavior probabilities pi^f, pi^c, pi^d over the runs,
%            together with the feasible ratio rho_t and the stagnation degree sigma_t
%     row 2  mean sizes of the regions R^F, R^B, R^I of P_t
%     row 3  criticality kappa_l of every constraint in the representative
%            (median IGD+) run; constraints in C*_t are those with the largest kappa
%   The figure is written to Results/figures/dynamics.pdf.
%
%   Name-value options: 'results' (default Experiments/Results), 'label' (default 'default')
%
%   Columns of metric.trace: 1 FE | 2-4 pi^f,pi^c,pi^d | 5-7 |R^F|,|R^B|,|R^I| |
%   8-11 |V^b|,|V^c|,|V^o|,|V^e| | 12-14 |S^f|,|S^c|,|S^d| | 15 rho | 16 sigma |
%   17 normalized diversity | 18 |C*| | 19 epsilon | 20 reversed flag | 21 mu_CR
%   metric.kappa: [FE, kappa_1, ..., kappa_L]

    here = fileparts(mfilename('fullpath'));
    opt  = struct('results',fullfile(here,'Results'),'label','default');
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    folder = fullfile(opt.results,opt.label,'Data','RACE');
    nP  = numel(problems);
    fig = figure('Color','w','Units','centimeters','Position',[2 2 5.2*nP 12]);
    tl  = tiledlayout(3,nP,'TileSpacing','compact','Padding','compact');
    for p = 1 : nP
        [T,K,igd] = LoadTraces(folder,problems{p});
        if isempty(T)
            warning('No trace found for %s.',problems{p});
            continue;
        end
        n  = min(cellfun(@(x)size(x,1),T));
        A  = cat(3,T{:});  A = A(1:n,:,:);
        M  = mean(A,3);
        FE = M(:,1);
        % Row 1: behavior probabilities and state
        ax = nexttile(tl,p); hold(ax,'on'); box(ax,'on');
        plot(ax,FE,M(:,2),'-','LineWidth',1.4,'DisplayName','\pi^f');
        plot(ax,FE,M(:,3),'-','LineWidth',1.4,'DisplayName','\pi^c');
        plot(ax,FE,M(:,4),'-','LineWidth',1.4,'DisplayName','\pi^d');
        plot(ax,FE,M(:,15),'k--','LineWidth',1.0,'DisplayName','\rho');
        plot(ax,FE,M(:,16),'k:','LineWidth',1.0,'DisplayName','\sigma');
        ylim(ax,[0 1]); title(ax,strrep(problems{p},'_','-'),'FontWeight','normal');
        if p == 1, ylabel(ax,'Probability / state'); legend(ax,'Location','best','FontSize',6); end
        % Row 2: region sizes
        ax = nexttile(tl,nP+p);
        area(ax,FE,M(:,5:7));
        if p == 1, ylabel(ax,'|R^r|'); legend(ax,{'R^F','R^B','R^I'},'Location','best','FontSize',6); end
        % Row 3: constraint criticality of the median run
        ax = nexttile(tl,2*nP+p);
        [~,r] = min(abs(igd-median(igd,'omitnan')));
        if ~isempty(K) && ~isempty(K{r}) && size(K{r},2) > 1
            plot(ax,K{r}(:,1),K{r}(:,2:end),'LineWidth',1.0);
            legend(ax,arrayfun(@(l)sprintf('\\kappa_{%d}',l),1:size(K{r},2)-1,'UniformOutput',false), ...
                   'Location','best','FontSize',6);
        end
        xlabel(ax,'FE');
        if p == 1, ylabel(ax,'\kappa_l'); end
    end
    out = fullfile(opt.results,'figures');
    [~,~] = mkdir(out);
    exportgraphics(fig,fullfile(out,'dynamics.pdf'),'ContentType','vector');
    fprintf('Written to %s\n',fullfile(out,'dynamics.pdf'));
end

function [T,K,igd] = LoadTraces(folder,prob)
    T = {}; K = {}; igd = [];
    files = dir(fullfile(folder,sprintf('RACE_%s_M*_D*_*.mat',prob)));
    for f = 1 : numel(files)
        if isempty(regexp(files(f).name,['^RACE_',prob,'_M\d+_D\d+_\d+\.mat$'],'once'))
            continue;
        end
        data = load(fullfile(folder,files(f).name),'metric');
        if ~isfield(data.metric,'trace')
            continue;
        end
        T{end+1} = data.metric.trace; %#ok<AGROW>
        if isfield(data.metric,'kappa')
            K{end+1} = data.metric.kappa; %#ok<AGROW>
        else
            K{end+1} = []; %#ok<AGROW>
        end
        v = NaN;
        if isfield(data.metric,'IGDp')
            v = data.metric.IGDp(end);
        end
        igd(end+1) = v; %#ok<AGROW>
    end
end
