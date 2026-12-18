function R = suite_summary(S,varargin)
%SUITE_SUMMARY  Per-suite +/-/= counts, best counts and average ranks
%
%   S = summarize_results('default',{'RACE_woSAS','RACE_woMCR','RACE_woRGVS','RACE'},'tag','ablation');
%   suite_summary(S)                    % IGD+ (default)
%   suite_summary(S,'metric','HV')
%
%   Groups the problems of S into the suites MW, LIRCMOP, DASCMOP,
%   C/DC-DTLZ, LVO and RWMOP, and prints for every algorithm except the
%   reference (last column) the numbers of problems on which it is
%   significantly better (+), worse (-) or equivalent (=) to the reference,
%   followed by the number of best results and the average rank of every
%   algorithm in each suite. This produces the rows of the summary tables
%   (ablation, extended ablation, best-performing algorithm per suite).
%   The LaTeX rows are written to <results>/<label>/<tag>_suites.tex
%   when 'file' is given.

    opt = struct('metric','IGDp','file','');
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    T     = S.table.(opt.metric);
    algs  = S.algs;
    nA    = numel(algs);
    names = {'MW','LIRCMOP','DASCMOP','DTLZ','LVO','RWMOP'};
    show  = {'MW','LIR-CMOP','DAS-CMOP','C/DC-DTLZ','LVO','RWMOP'};
    group = zeros(numel(S.problems),1);
    for g = 1 : numel(names)
        group(contains(S.problems,names{g})) = g;
    end
    lines = {};
    fprintf('\n%-12s',opt.metric);
    fprintf('%22s',algs{:}); fprintf('\n');
    for g = [unique(group(group>0))',0]
        if g == 0
            idx = true(size(group)); name = sprintf('Total (%d)',numel(group));
        else
            idx = group==g; name = sprintf('%s (%d)',show{g},sum(idx));
        end
        cells = cell(1,nA);
        for a = 1 : nA
            if a < nA
                sg = T.sign(idx,a);
                cells{a} = sprintf('%d/%d/%d',sum(sg=='+'),sum(sg=='-'),sum(sg=='='));
            else
                cells{a} = '--';
            end
        end
        best = sum(T.best(idx,:),1);
        rank = mean(T.rank(idx,:),1,'omitnan');
        fprintf('%-12s',name); fprintf('%22s',cells{:}); fprintf('\n');
        fprintf('%-12s','  #best');  fprintf('%22d',best); fprintf('\n');
        fprintf('%-12s','  rank');   fprintf('%22.2f',rank); fprintf('\n');
        lines{end+1} = sprintf('%s & %s \\\\',name,strjoin(cells,' & ')); %#ok<AGROW>
        lines{end+1} = sprintf('\\quad \\#best & %s \\\\',strjoin(arrayfun(@num2str,best,'UniformOutput',false),' & ')); %#ok<AGROW>
        lines{end+1} = sprintf('\\quad Avg. rank & %s \\\\',strjoin(arrayfun(@(x)sprintf('%.2f',x),rank,'UniformOutput',false),' & ')); %#ok<AGROW>
    end
    R = lines;
    if ~isempty(opt.file)
        fid = fopen(opt.file,'w');
        fprintf(fid,'%s\n',lines{:});
        fclose(fid);
    end
end
