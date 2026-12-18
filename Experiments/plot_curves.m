function plot_curves(problems,varargin)
%PLOT_CURVES  Median IGD+ convergence curves of RACE and the compared algorithms
%
%   plot_curves({'MW1','MW3','MW11','MW14'})
%
%   Reads Results/curves (created by run_experiments('curves')), in which
%   every run stores 20 intermediate populations. For each problem the
%   median IGD+ over the runs is plotted against the number of function
%   evaluations; checkpoints at which fewer than half of the runs have a
%   feasible solution are not drawn (IGD+ undefined), so the start of each
%   curve shows when feasible solutions are found. The figure is written
%   to Results/figures/curves.pdf.
%
%   Name-value options
%   'results'  results root      (default Experiments/Results)
%   'label'    result label      (default 'curves')
%   'algs'     algorithm names   (default the five compared algorithms and RACE)
%   'cols'     subplots per row  (default 4)
%   'log'      logarithmic y-axis (default true)

    here = fileparts(mfilename('fullpath'));
    opt  = struct('results',fullfile(here,'Results'),'label','curves', ...
                  'algs',{{'CMOEA2S','DVCEA','PRCEA','CMOEAAOP','APSEA','RACE'}}, ...
                  'cols',4,'log',true);
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    addpath(genpath(fileparts(here)));
    nP    = numel(problems);
    rows  = ceil(nP/opt.cols);
    style = {'-','--',':','-.','--','-'};
    mark  = {'o','s','d','^','v','p'};
    fig   = figure('Color','w','Units','centimeters','Position',[2 2 4.6*opt.cols 4.0*rows+1.2]);
    tl    = tiledlayout(rows,opt.cols,'TileSpacing','compact','Padding','compact');
    for p = 1 : nP
        nexttile(tl); hold on; box on;
        for a = 1 : numel(opt.algs)
            [FE,V] = LoadCurves(fullfile(opt.results,opt.label,'Data',opt.algs{a}),opt.algs{a},problems{p});
            if isempty(FE)
                continue;
            end
            okRuns = sum(~isnan(V),2) >= size(V,2)/2;
            med    = nan(size(FE));
            for k = 1 : numel(FE)
                if okRuns(k)
                    med(k) = median(V(k,~isnan(V(k,:))));
                end
            end
            lw = 1.0 + 0.8*strcmp(opt.algs{a},'RACE');
            plot(FE,med,'LineStyle',style{mod(a-1,6)+1},'Marker',mark{mod(a-1,6)+1}, ...
                 'MarkerSize',3,'LineWidth',lw,'DisplayName',strrep(opt.algs{a},'CMOEA','CMOEA-'));
        end
        if opt.log
            set(gca,'YScale','log');
        end
        title(strrep(problems{p},'_','-'),'FontWeight','normal');
        xlabel('FE'); ylabel('IGD^+');
        set(gca,'FontSize',8);
    end
    lg = legend('Orientation','horizontal','NumColumns',numel(opt.algs));
    lg.Layout.Tile = 'north';
    out = fullfile(opt.results,'figures');
    [~,~] = mkdir(out);
    exportgraphics(fig,fullfile(out,'curves.pdf'),'ContentType','vector');
    fprintf('Written to %s\n',fullfile(out,'curves.pdf'));
end

function [FE,V] = LoadCurves(folder,alg,prob)
% FE: checkpoints, V(k,r): IGD+ of run r at checkpoint k (NaN if infeasible)
    FE = []; V = [];
    files = dir(fullfile(folder,sprintf('%s_%s_M*_D*_*.mat',alg,prob)));
    for f = 1 : numel(files)
        if isempty(regexp(files(f).name,['^',alg,'_',prob,'_M\d+_D\d+_\d+\.mat$'],'once'))
            continue;
        end
        data = load(fullfile(folder,files(f).name),'result','metric');
        fe   = cell2mat(data.result(:,1));
        v    = data.metric.IGDp(:);
        if isempty(FE)
            FE = fe;
        end
        n = min(numel(FE),numel(v));
        FE = FE(1:n); v = v(1:n);
        if ~isempty(V)
            V = V(1:n,:);
        end
        V(:,end+1) = v; %#ok<AGROW>
    end
end
