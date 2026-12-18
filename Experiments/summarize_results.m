function S = summarize_results(label,algs,varargin)
%SUMMARIZE_RESULTS  Tables for the revised manuscript (mean/std, Wilcoxon,
%   +/-/=, best counts, mean ranks, runtime, representative runs).
%
%   S = summarize_results('default',{'CMOEA2S','DVCEA','PRCEA','CMOEAAOP','APSEA','RACE'})
%   S = summarize_results('default',{'RACE_woSAS','RACE_woMCR','RACE_woRGVS','RACE'},'tag','ablation')
%
%   The last algorithm is the reference of the Wilcoxon rank-sum test.
%   Name-value options
%   'results'  results root used by run_experiments (default Experiments/Results)
%   'extra'    additional Data folders searched for algorithms whose runs
%              were produced elsewhere, e.g. {'D:\PlatEMO\Data'}
%   'problems' cell array of problem class names (default: all problems found)
%   'metrics'  {'IGDp','HV'} (default)
%   'tag'      prefix of the output files (default 'summary')
%
%   Treatment of invalid runs (a run without any feasible solution):
%   IGD+ is NaN in PlatEMO. It is excluded from the mean and standard
%   deviation, the number of such runs is reported, and it is regarded as
%   the worst value (+Inf) in the Wilcoxon test and in the ranking.
%   HV of an empty feasible set is set to 0.
%
%   Output files in <results>/<label>/: <tag>_<metric>.csv, <tag>_<metric>.tex,
%   <tag>_runtime.csv, <tag>_median_runs.csv; S also contains all raw values.

    here = fileparts(mfilename('fullpath'));
    opt  = struct('results',fullfile(here,'Results'),'extra',{{}},'problems',{{}}, ...
                  'metrics',{{'IGDp','HV'}},'tag','summary');
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    addpath(genpath(fileparts(here)));
    root = fullfile(opt.results,label);
    nA   = numel(algs);

    %% Collect files
    dirs = cell(1,nA);
    for a = 1 : nA
        cand = [{fullfile(root,'Data',algs{a})},cellfun(@(d)fullfile(d,algs{a}),opt.extra,'UniformOutput',false)];
        dirs{a} = cand(cellfun(@(d)exist(d,'dir')==7,cand));
        if isempty(dirs{a})
            warning('No data folder found for %s.',algs{a});
        end
    end
    if isempty(opt.problems)
        opt.problems = FindProblems(dirs{end},algs{end});
    end
    nP = numel(opt.problems);

    %% Load values
    S.algs = algs; S.problems = opt.problems; S.MD = zeros(nP,2);
    for m = 1 : numel(opt.metrics)
        S.(opt.metrics{m}) = cell(nP,nA);
    end
    S.runtime = cell(nP,nA);
    S.runs    = cell(nP,nA);
    for p = 1 : nP
        for a = 1 : nA
            [vals,rt,runs,MD] = LoadRuns(dirs{a},algs{a},opt.problems{p},opt.metrics);
            for m = 1 : numel(opt.metrics)
                S.(opt.metrics{m}){p,a} = vals(:,m);
            end
            S.runtime{p,a} = rt;
            S.runs{p,a}    = runs;
            if ~isempty(MD)
                S.MD(p,:) = MD;
            end
        end
    end

    %% Tables of every metric
    for m = 1 : numel(opt.metrics)
        met   = opt.metrics{m};
        isMin = ~strcmpi(met,'HV');
        T     = MetricTable(S.(met),isMin);
        S.table.(met) = T;
        WriteCSV(fullfile(root,sprintf('%s_%s.csv',opt.tag,met)),T,algs,opt.problems,S.MD);
        WriteTeX(fullfile(root,sprintf('%s_%s.tex',opt.tag,met)),T,algs,opt.problems,met);
        fprintf('\n===== %s (%s) =====\n',met,label);
        PrintTable(T,algs,opt.problems);
    end

    %% Runtime
    RT = cellfun(@(x)mean(x),S.runtime);
    S.table.runtime = RT;
    C  = [{'Problem'},algs;opt.problems(:),num2cell(RT);{'Average'},num2cell(mean(RT,1,'omitnan'))];
    writecell(C,fullfile(root,sprintf('%s_runtime.csv',opt.tag)));
    fprintf('\n===== Mean runtime (s) =====\n');
    fprintf('%-12s',''); fprintf('%14s',algs{:}); fprintf('\n');
    fprintf('%-12s','Average'); fprintf('%14.2f',mean(RT,1,'omitnan')); fprintf('\n');

    %% Representative (median IGD+) run of every algorithm on every problem
    if isfield(S,'IGDp')
        Med = zeros(nP,nA);
        for p = 1 : nP
            for a = 1 : nA
                Med(p,a) = MedianRun(S.IGDp{p,a},S.runs{p,a});
            end
        end
        S.medianRun = Med;
        writecell([{'Problem'},algs;opt.problems(:),num2cell(Med)],fullfile(root,sprintf('%s_median_runs.csv',opt.tag)));
    end
    save(fullfile(root,sprintf('%s.mat',opt.tag)),'S');
end

%% ======================= Loading =======================
function probs = FindProblems(dirs,alg)
    probs = {};
    for d = 1 : numel(dirs)
        files = dir(fullfile(dirs{d},sprintf('%s_*_M*_D*_*.mat',alg)));
        for f = 1 : numel(files)
            tok = regexp(files(f).name,['^',alg,'_(.+)_M\d+_D\d+_\d+\.mat$'],'tokens','once');
            if ~isempty(tok)
                probs{end+1} = tok{1}; %#ok<AGROW>
            end
        end
    end
    probs = unique(probs,'stable');
end

function [vals,rt,runs,MD] = LoadRuns(dirs,alg,prob,metrics)
    vals = zeros(0,numel(metrics)); rt = zeros(0,1); runs = zeros(0,1); MD = [];
    seen = [];
    for d = 1 : numel(dirs)
        files = dir(fullfile(dirs{d},sprintf('%s_%s_M*_D*_*.mat',alg,prob)));
        for f = 1 : numel(files)
            tok = regexp(files(f).name,['^',alg,'_',prob,'_M(\d+)_D(\d+)_(\d+)\.mat$'],'tokens','once');
            if isempty(tok)
                continue;
            end
            r = str2double(tok{3});
            if ismember(r,seen)
                continue;
            end
            seen(end+1) = r; %#ok<AGROW>
            MD   = [str2double(tok{1}),str2double(tok{2})];
            data = load(fullfile(dirs{d},files(f).name),'result','metric');
            v    = nan(1,numel(metrics));
            for m = 1 : numel(metrics)
                if isfield(data.metric,metrics{m})
                    v(m) = data.metric.(metrics{m})(end);
                else
                    % Metric not stored: compute it from the final population
                    Pro  = feval(prob,'M',MD(1),'D',MD(2));
                    v(m) = Pro.CalMetric(metrics{m},data.result{end,2});
                end
            end
            vals(end+1,:) = v;                     %#ok<AGROW>
            rt(end+1,1)   = data.metric.runtime;   %#ok<AGROW>
            runs(end+1,1) = r;                     %#ok<AGROW>
        end
    end
end

%% ======================= Statistics =======================
function T = MetricTable(V,isMin)
% V{p,a}: values of algorithm a on problem p
    [nP,nA] = size(V);
    T.mean = nan(nP,nA); T.std = nan(nP,nA); T.fail = zeros(nP,nA);
    T.sign = repmat('=',nP,nA); T.best = false(nP,nA); T.rank = nan(nP,nA);
    for p = 1 : nP
        Sub = cell(1,nA);
        for a = 1 : nA
            x = V{p,a};
            if isMin
                ok = ~isnan(x);
                T.fail(p,a) = sum(~ok);
                if any(ok)
                    T.mean(p,a) = mean(x(ok));
                    T.std(p,a)  = std(x(ok));
                end
                x(~ok) = inf;
                Sub{a} = x;          % smaller is better
            else
                x(isnan(x)) = 0;
                T.mean(p,a) = mean(x);
                T.std(p,a)  = std(x);
                Sub{a} = -x;         % convert to "smaller is better"
            end
        end
        % Wilcoxon rank-sum test against the last algorithm
        ref = Sub{nA};
        for a = 1 : nA-1
            if isempty(Sub{a}) || isempty(ref)
                T.sign(p,a) = ' ';
                continue;
            end
            if all(isinf(Sub{a})) && all(isinf(ref))
                pv = 1;
            else
                pv = ranksum(Sub{a},ref);
            end
            if pv < 0.05
                R = tiedrank([Sub{a};ref]);
                if mean(R(1:numel(Sub{a}))) < mean(R(numel(Sub{a})+1:end))
                    T.sign(p,a) = '+';
                else
                    T.sign(p,a) = '-';
                end
            end
        end
        T.sign(p,nA) = ' ';
        % Best algorithm and ranks: fewer invalid runs first, then the mean
        key = T.mean(p,:);
        if ~isMin
            key = -key;
        end
        key(isnan(key)) = inf;
        [~,~,ic] = unique([T.fail(p,:)',key'],'rows');
        T.rank(p,:) = tiedrank(ic)';
        T.best(p,:) = ic' == min(ic);
    end
    T.count     = [sum(T.sign=='+',1);sum(T.sign=='-',1);sum(T.sign=='=',1)];
    T.bestCount = sum(T.best,1);
    T.meanRank  = mean(T.rank,1,'omitnan');
end

%% ======================= Output =======================
function PrintTable(T,algs,probs)
    fprintf('%-12s',''); fprintf('%24s',algs{:}); fprintf('\n');
    for p = 1 : numel(probs)
        fprintf('%-12s',probs{p});
        for a = 1 : numel(algs)
            s = sprintf('%.3e(%.1e)%c',T.mean(p,a),T.std(p,a),T.sign(p,a));
            if T.fail(p,a) > 0
                s = [s,sprintf('[%d]',T.fail(p,a))]; %#ok<AGROW>
            end
            if T.best(p,a)
                s = ['*',s]; %#ok<AGROW>
            end
            fprintf('%24s',s);
        end
        fprintf('\n');
    end
    cnt = arrayfun(@(a)sprintf('%d/%d/%d',T.count(1,a),T.count(2,a),T.count(3,a)),1:numel(algs)-1,'UniformOutput',false);
    fprintf('%-12s','+/-/='); fprintf('%24s',cnt{:}); fprintf('\n');
    fprintf('%-12s','#best'); fprintf('%24d',T.bestCount); fprintf('\n');
    fprintf('%-12s','mean rank'); fprintf('%24.2f',T.meanRank); fprintf('\n');
end

function WriteCSV(file,T,algs,probs,MD)
    head = {'Problem','M','D'};
    for a = 1 : numel(algs)
        head = [head,{[algs{a},'_mean'],[algs{a},'_std'],[algs{a},'_sign'],[algs{a},'_invalid']}]; %#ok<AGROW>
    end
    C = head;
    for p = 1 : numel(probs)
        row = {probs{p},MD(p,1),MD(p,2)};
        for a = 1 : numel(algs)
            row = [row,{T.mean(p,a),T.std(p,a),T.sign(p,a),T.fail(p,a)}]; %#ok<AGROW>
        end
        C(end+1,:) = row; %#ok<AGROW>
    end
    nA = numel(algs);
    C(end+1,:) = [{'+/-/=','',''},repmat({''},1,4*nA)];
    for a = 1 : nA-1
        C{end,4+4*(a-1)} = sprintf('%d/%d/%d',T.count(1,a),T.count(2,a),T.count(3,a));
    end
    C(end+1,:) = [{'#best','',''},repmat({''},1,4*nA)];
    C(end+1,:) = [{'mean rank','',''},repmat({''},1,4*nA)];
    for a = 1 : nA
        C{end-1,4+4*(a-1)} = T.bestCount(a);
        C{end,4+4*(a-1)}   = T.meanRank(a);
    end
    writecell(C,file);
end

function WriteTeX(file,T,algs,probs,met)
    fid = fopen(file,'w');
    fprintf(fid,'%% %s, generated by summarize_results.m; best mean in bold, [k]: k invalid runs\n',met);
    fprintf(fid,'Problem & %s \\\\\n\\hline\n',strjoin(algs,' & '));
    for p = 1 : numel(probs)
        fprintf(fid,'%s',strrep(probs{p},'_','\_'));
        for a = 1 : numel(algs)
            if isnan(T.mean(p,a))
                s = 'NaN';
            else
                s = sprintf('%s (%s)',TeXNum(T.mean(p,a)),TeXNum(T.std(p,a)));
            end
            if T.best(p,a)
                s = ['\textbf{',s,'}']; %#ok<AGROW>
            end
            if T.sign(p,a) ~= ' '
                switch T.sign(p,a)
                    case '+', s = [s,'$^{+}$']; %#ok<AGROW>
                    case '-', s = [s,'$^{-}$']; %#ok<AGROW>
                    otherwise, s = [s,'$^{\approx}$']; %#ok<AGROW>
                end
            end
            if T.fail(p,a) > 0
                s = [s,sprintf('[%d]',T.fail(p,a))]; %#ok<AGROW>
            end
            fprintf(fid,' & %s',s);
        end
        fprintf(fid,' \\\\\n');
    end
    fprintf(fid,'\\hline\n$+/-/\\approx$');
    for a = 1 : numel(algs)-1
        fprintf(fid,' & %d/%d/%d',T.count(1,a),T.count(2,a),T.count(3,a));
    end
    fprintf(fid,' & -- \\\\\n#best');
    fprintf(fid,' & %d',T.bestCount);
    fprintf(fid,' \\\\\nMean rank');
    fprintf(fid,' & %.2f',T.meanRank);
    fprintf(fid,' \\\\\n');
    fclose(fid);
end

function s = TeXNum(x)
    s = sprintf('%.4e',x);
    tok = regexp(s,'^(.*)e([+-])0*(\d+)$','tokens','once');
    if isempty(tok)
        return;
    elseif tok{2} == '+'
        s = sprintf('%se+%s',tok{1},tok{3});
    else
        s = sprintf('%se$-$%s',tok{1},tok{3});
    end
end

function r = MedianRun(x,runs)
    ok = ~isnan(x);
    if ~any(ok)
        r = NaN;
        return;
    end
    x = x(ok); runs = runs(ok);
    [~,i] = min(abs(x-median(x)));
    r = runs(i);
end
