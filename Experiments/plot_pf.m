function plot_pf(problems,varargin)
%PLOT_PF  Final fronts of the representative runs of all algorithms
%
%   plot_pf({'LIRCMOP5','LIRCMOP7','LIRCMOP11','LIRCMOP13'},'name','pf_lir')
%
%   For every problem (row) and algorithm (column), the feasible
%   nondominated solutions of the representative run are drawn on top of
%   the reference Pareto front (GetOptimum(10000)). The representative run
%   is the valid run whose IGD+ is closest to the median IGD+ of the valid
%   runs (Section IV-A); if no run is valid, the empty panel is marked
%   "no feasible solution". The figure is written to
%   Results/figures/<name>.png (300 dpi) and <name>.pdf.
%
%   Name-value options
%   'results'  results root   (default Experiments/Results)
%   'label'    result label   (default 'default')
%   'algs'     algorithms     (default the five compared algorithms and RACE)
%   'name'     file name      (default 'pf')
%   'M'        cell array of the numbers of objectives, e.g. {2,2,2,3}
%              (default: read from the file names)

    here = fileparts(mfilename('fullpath'));
    opt  = struct('results',fullfile(here,'Results'),'label','default', ...
                  'algs',{{'CMOEA2S','DVCEA','PRCEA','CMOEAAOP','APSEA','RACE'}}, ...
                  'name','pf','M',{{}});
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    addpath(genpath(fileparts(here)));
    nP  = numel(problems);
    nA  = numel(opt.algs);
    fig = figure('Color','w','Units','centimeters','Position',[1 1 3.0*nA 3.0*nP]);
    tl  = tiledlayout(nP,nA,'TileSpacing','tight','Padding','compact');
    for p = 1 : nP
        PF = [];
        for a = 1 : nA
            [Pop,MD] = Representative(fullfile(opt.results,opt.label,'Data',opt.algs{a}),opt.algs{a},problems{p});
            if isempty(PF) && ~isempty(MD)
                Pro = feval(problems{p},'M',MD(1),'D',MD(2));
                PF  = Pro.optimum;
            end
            ax = nexttile(tl);
            hold(ax,'on'); box(ax,'on');
            if ~isempty(PF)
                if size(PF,2) == 2
                    plot(ax,PF(:,1),PF(:,2),'.','Color',[.75 .75 .75],'MarkerSize',3);
                else
                    plot3(ax,PF(:,1),PF(:,2),PF(:,3),'.','Color',[.75 .75 .75],'MarkerSize',3);
                end
            end
            if ~isempty(Pop)
                Obj = Pop.best.objs;
                if size(Obj,2) == 2
                    plot(ax,Obj(:,1),Obj(:,2),'o','MarkerSize',3,'MarkerFaceColor',[.85 .2 .1],'MarkerEdgeColor','none');
                else
                    plot3(ax,Obj(:,1),Obj(:,2),Obj(:,3),'o','MarkerSize',3,'MarkerFaceColor',[.85 .2 .1],'MarkerEdgeColor','none');
                    view(ax,135,30);
                end
            else
                text(ax,0.5,0.5,'no feasible solution','Units','normalized','HorizontalAlignment','center','FontSize',7);
            end
            set(ax,'FontSize',6);
            if p == 1
                title(ax,strrep(opt.algs{a},'CMOEA','CMOEA-'),'FontWeight','normal','FontSize',8);
            end
            if a == 1
                ylabel(ax,strrep(problems{p},'_','-'),'FontSize',8);
            end
        end
    end
    out = fullfile(opt.results,'figures');
    [~,~] = mkdir(out);
    exportgraphics(fig,fullfile(out,[opt.name,'.png']),'Resolution',300);
    exportgraphics(fig,fullfile(out,[opt.name,'.pdf']),'ContentType','vector');
    fprintf('Written to %s\n',fullfile(out,[opt.name,'.png']));
end

function [Pop,MD] = Representative(folder,alg,prob)
% Final population of the run whose IGD+ is closest to the median IGD+
    Pop = []; MD = [];
    files = dir(fullfile(folder,sprintf('%s_%s_M*_D*_*.mat',alg,prob)));
    vals  = []; names = {};
    for f = 1 : numel(files)
        tok = regexp(files(f).name,['^',alg,'_',prob,'_M(\d+)_D(\d+)_\d+\.mat$'],'tokens','once');
        if isempty(tok)
            continue;
        end
        MD   = [str2double(tok{1}),str2double(tok{2})];
        data = load(fullfile(folder,files(f).name),'metric');
        vals(end+1)  = data.metric.IGDp(end); %#ok<AGROW>
        names{end+1} = files(f).name;          %#ok<AGROW>
    end
    ok = ~isnan(vals);
    if ~any(ok)
        return;
    end
    v = vals(ok); n = names(ok);
    [~,i] = min(abs(v-median(v)));
    data  = load(fullfile(folder,n{i}),'result');
    Pop   = data.result{end,2};
end
