function S = sensitivity_summary(varargin)
%SENSITIVITY_SUMMARY  Results of the one-at-a-time parameter study (Section IV-G)
%
%   S = sensitivity_summary
%
%   Reads the runs of run_experiments('sensitivity'): the default setting is
%   in Results/default, every other setting in Results/sens_<name>_<value>.
%   For every parameter and every examined value it computes
%     - the mean IGD+ on each of the ten problems (invalid runs = worst),
%     - the average rank of the value among the values of that parameter,
%     - the numbers of problems on which the value is significantly better
%       (+) or worse (-) than the default value (Wilcoxon rank-sum, 0.05).
%   It prints a table, writes the LaTeX rows of Table S-XI to
%   Results/sensitivity_rows.tex and draws Results/figures/sensitivity.pdf
%   (average rank of every value, one panel per parameter; 4 key parameters).
%
%   Name-value options: 'results' (Experiments/Results), 'runs' (all found)

    here = fileparts(mfilename('fullpath'));
    opt  = struct('results',fullfile(here,'Results'));
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    names    = {'tau','lambda','xi','theta'};
    texnames = {'\tau','\lambda','\xi','\theta_o=\theta_c'};
    defaults = [0.3 0.5 0.5 0.7];
    grid     = {[0.1 0.3 1.0],[0 0.5 1.0],[0.25 0.5 0.75],[0.5 0.7 0.9]};
    probs    = {'MW2','MW5','MW11','MW13','LIRCMOP2','LIRCMOP7','DASCMOP2','DASCMOP7','C3_DTLZ4','DC2_DTLZ3'};
    nP = numel(probs);
    S  = struct('name',names,'values',grid,'meanIGD',[],'rank',[],'better',[],'worse',[]);
    lines = {};
    fprintf('\n%-8s %-6s %10s %6s %6s\n','Param','Value','AvgRank','+','-');
    for k = 1 : numel(names)
        vals = grid{k};
        V    = cell(nP,numel(vals));
        for j = 1 : numel(vals)
            if abs(vals(j)-defaults(k)) < 1e-12
                label = 'default';
            else
                label = sprintf('sens_%s_%g',names{k},vals(j));
            end
            for p = 1 : nP
                V{p,j} = LoadIGD(fullfile(opt.results,label,'Data','RACE'),probs{p});
            end
        end
        d   = find(abs(vals-defaults(k))<1e-12,1);
        M   = cellfun(@(x)mean(x(isfinite(x))),V);
        Key = cellfun(@(x)mean(min(x,realmax)),V);           % invalid runs count as worst
        Rk  = zeros(nP,numel(vals));
        B   = zeros(1,numel(vals));  W = zeros(1,numel(vals));
        for p = 1 : nP
            Rk(p,:) = tiedrank(Key(p,:));
            for j = 1 : numel(vals)
                if j == d || isempty(V{p,j}) || isempty(V{p,d}), continue; end
                if ranksum(V{p,j},V{p,d}) < 0.05
                    if median(V{p,j}) < median(V{p,d}), B(j) = B(j) + 1; else, W(j) = W(j) + 1; end
                end
            end
        end
        S(k).meanIGD = M; S(k).rank = mean(Rk,1); S(k).better = B; S(k).worse = W;
        cells = cell(1,numel(vals));
        for j = 1 : numel(vals)
            fprintf('%-8s %-6g %10.2f %6d %6d\n',names{k},vals(j),S(k).rank(j),B(j),W(j));
            if j == d
                cells{j} = sprintf('\\textbf{%g}: %.2f',vals(j),S(k).rank(j));
            else
                cells{j} = sprintf('%g: %.2f (%d/%d)',vals(j),S(k).rank(j),B(j),W(j));
            end
        end
        lines{end+1} = sprintf('$%s$ & %s \\\\',texnames{k},strjoin(cells,' & ')); %#ok<AGROW>
    end
    fid = fopen(fullfile(opt.results,'sensitivity_rows.tex'),'w');
    fprintf(fid,'%% parameter & value: average rank (+/- against default)\n');
    fprintf(fid,'%s\n',lines{:});
    fclose(fid);
    % Figure
    fig = figure('Color','w','Units','centimeters','Position',[2 2 18 5]);
    tl  = tiledlayout(1,4,'TileSpacing','compact','Padding','compact');
    for k = 1 : numel(names)
        ax = nexttile(tl);
        bar(ax,S(k).rank,0.6);
        set(ax,'XTickLabel',arrayfun(@(v)sprintf('%g',v),grid{k},'UniformOutput',false),'FontSize',7);
        ylim(ax,[1 3]); title(ax,['$',texnames{k},'$'],'Interpreter','latex');
        if k == 1, ylabel(ax,'Avg. rank'); end
    end
    [~,~] = mkdir(fullfile(opt.results,'figures'));
    exportgraphics(fig,fullfile(opt.results,'figures','sensitivity.pdf'),'ContentType','vector');
end

function v = LoadIGD(folder,prob)
% IGD+ of all runs of RACE on prob; invalid runs (NaN) become +Inf
    v = [];
    files = dir(fullfile(folder,sprintf('RACE_%s_M*_D*_*.mat',prob)));
    for f = 1 : numel(files)
        if isempty(regexp(files(f).name,['^RACE_',prob,'_M\d+_D\d+_\d+\.mat$'],'once')), continue; end
        data = load(fullfile(folder,files(f).name),'metric');
        x = data.metric.IGDp(end);
        if isnan(x), x = inf; end
        v(end+1,1) = x; %#ok<AGROW>
    end
end
