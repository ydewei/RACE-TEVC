function best = tune_summary(varargin)
%TUNE_SUMMARY  Choose the parameter setting of RACE with the best HV on the RWMOPs
%
%   best = tune_summary
%
%   Compares the default setting (Results/default, from run_experiments('rwmop'))
%   with the 13 alternative settings of run_experiments('rwtune') using
%   hv_common (common normalization per problem). The settings are ranked on
%   every problem by their mean HV; the setting with the best average rank is
%   reported, together with the number of problems on which it is
%   significantly better or worse than the default (Wilcoxon, 0.05).
%
%   IMPORTANT (see the comments in README section 17): if the selected
%   setting is used in the paper, it must be used for ALL problems or the
%   paper must state that it was tuned on the RWMOPs while the compared
%   algorithms use their default parameters.
%
%   Options: 'results' (Experiments/Results), 'problems' (default 48 RWMOPs)

    here = fileparts(mfilename('fullpath'));
    opt  = struct('results',fullfile(here,'Results'),'problems',{{}});
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    labels = {'T01_GA','T02_Icv','T03_Icv_GA','T04_Fmin05','T05_noRev','T06_xi025','T07_xi075', ...
              'T08_tau01','T09_tau10','T10_rC10','T11_CR03','T12_lambda1','T13_theta05'};
    entries = [cellfun(@(l){['rwtune_',l],'RACE'},labels,'UniformOutput',false)';{{'default','RACE'}}];
    entries = vertcat(entries{:});
    names   = [labels,{'T00_default'}];
    S = hv_common(entries,'results',opt.results,'problems',opt.problems,'names',names,'tag','rw_tune');
    avgRank = mean(S.rank,1);
    [~,order] = sort(avgRank);
    fprintf('\nSettings ordered by average rank of mean HV:\n');
    for k = order
        if k < numel(names)
            fprintf('%-14s rank %.2f  vs default +/-/= %d/%d/%d  feasible runs %d\n',names{k},avgRank(k), ...
                sum(S.sign(:,k)=='+'),sum(S.sign(:,k)=='-'),sum(S.sign(:,k)=='='),sum(S.feasRuns(:,k)));
        else
            fprintf('%-14s rank %.2f  (reference)  feasible runs %d\n',names{k},avgRank(k),sum(S.feasRuns(:,k)));
        end
    end
    best = names{order(1)};
    fprintf('\nBest setting: %s\n',best);
end
