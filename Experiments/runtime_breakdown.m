function T = runtime_breakdown(varargin)
%RUNTIME_BREAKDOWN  Share of the running time of each component of RACE
%
%   T = runtime_breakdown
%
%   RACE accumulates the wall-clock time of its components in
%   metric.timing = [scheduling, partition of P_t, relations+subspaces,
%   reproduction, function evaluation, cooperative selection+archive].
%   This script averages these times over all runs of RACE in
%   Results/default and reports, for every suite, the mean total time per
%   run and the percentage of each component (Table VII and Section IV-H;
%   Reviewer 3, comment 3). LaTeX rows are written to
%   Results/default/runtime_breakdown.tex.
%
%   Name-value options: 'results' (Experiments/Results), 'label' ('default'), 'alg' ('RACE')

    here = fileparts(mfilename('fullpath'));
    opt  = struct('results',fullfile(here,'Results'),'label','default','alg','RACE');
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    folder = fullfile(opt.results,opt.label,'Data',opt.alg);
    files  = dir(fullfile(folder,[opt.alg,'_*.mat']));
    suites = {'MW','LIRCMOP','DASCMOP','DTLZ','LVO','RWMOP'};
    show   = {'MW','LIR-CMOP','DAS-CMOP','C/DC-DTLZ','LVO','RWMOP'};
    acc    = zeros(numel(suites),6);  tot = zeros(numel(suites),1);  cnt = zeros(numel(suites),1);
    for f = 1 : numel(files)
        g = find(cellfun(@(s)contains(files(f).name,['_',s]),suites),1);
        if isempty(g), continue; end
        data = load(fullfile(folder,files(f).name),'metric');
        if ~isfield(data.metric,'timing'), continue; end
        acc(g,:) = acc(g,:) + data.metric.timing;
        tot(g)   = tot(g) + data.metric.runtime;
        cnt(g)   = cnt(g) + 1;
    end
    comp = {'Sched.','Partition','Relation','Reprod.','Eval.','Selection'};
    fprintf('\n%-10s %8s','Suite','Time(s)'); fprintf('%10s',comp{:}); fprintf('\n');
    lines = {};
    T = struct('suite',{},'time',{},'share',{});
    for g = 1 : numel(suites)
        if cnt(g) == 0, continue; end
        share = 100*acc(g,:)/sum(acc(g,:));
        fprintf('%-10s %8.2f',show{g},tot(g)/cnt(g)); fprintf('%9.1f%%',share); fprintf('\n');
        lines{end+1} = sprintf('%s & %.2f & %s \\\\',show{g},tot(g)/cnt(g), ...
            strjoin(arrayfun(@(x)sprintf('%.1f',x),share,'UniformOutput',false),' & ')); %#ok<AGROW>
        T(end+1) = struct('suite',show{g},'time',tot(g)/cnt(g),'share',share); %#ok<AGROW>
    end
    fid = fopen(fullfile(opt.results,opt.label,'runtime_breakdown.tex'),'w');
    fprintf(fid,'%s\n',lines{:});
    fclose(fid);
end
