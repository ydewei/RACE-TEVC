function S = hv_common(entries,varargin)
%HV_COMMON  HV with a common normalization on the real-world problems
%
%   S = hv_common({'default','CMOEA2S'; 'default','DVCEA'; 'default','PRCEA'; ...
%                  'default','CMOEAAOP'; 'default','APSEA'; 'default','RACE'})
%
%   PlatEMO's HV.m normalizes the objectives by min(0, minimum of the
%   evaluated set) and 1.1 times the reference point, so the lower bound
%   depends on the set itself; on RWMOPs with negative objectives a single
%   feasible point can obtain HV = 1. For a fair comparison this function
%   uses one normalization per problem for all entries:
%     z_min = componentwise minimum of the feasible solutions of ALL runs of
%             ALL entries on the problem,
%     z_max = reference point of PlatEMO (Problem.optimum); a component that
%             does not exceed z_min is replaced by the maximum of all
%             feasible solutions,
%     HV    = exact HV (M <= 3) of the feasible nondominated solutions of a
%             run after (F - z_min)./(1.1*(z_max - z_min)), reference point
%             (1,...,1); a run without feasible solutions has HV = 0.
%
%   entries   n-by-2 cell array {label, algorithm}; the label is the result
%             folder (Results/<label>), so different parameter settings of
%             RACE (e.g. 'rwtune_T01_GA','RACE') are separate entries.
%             The LAST entry is the reference of the Wilcoxon test.
%   Options   'results' (Experiments/Results), 'problems' (default: the 48
%             RWMOPs with M <= 3), 'names' (column names), 'tag' ('rw_hv')
%   Output    S.hv{p,e} (HV of every run), S.mean, S.std, S.sign (+/-/=),
%             S.rank, S.best, S.feasRuns; tables <results>/<tag>.csv and .tex

    here = fileparts(mfilename('fullpath'));
    opt  = struct('results',fullfile(here,'Results'),'problems',{{}},'names',{{}},'tag','rw_hv');
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    addpath(genpath(fileparts(here)));
    if isempty(opt.problems)
        opt.problems = arrayfun(@(i)sprintf('RWMOP%d',i),setdiff(1:50,[11 46]),'UniformOutput',false);
    end
    if isempty(opt.names)
        opt.names = cellfun(@(l,a)ShortName(l,a),entries(:,1),entries(:,2),'UniformOutput',false)';
    end
    nP = numel(opt.problems);  nE = size(entries,1);
    S  = struct('problems',{opt.problems},'names',{opt.names});
    S.hv = cell(nP,nE); S.mean = nan(nP,nE); S.std = nan(nP,nE); S.feasRuns = zeros(nP,nE);
    S.sign = repmat(' ',nP,nE); S.rank = nan(nP,nE); S.best = false(nP,nE);
    for p = 1 : nP
        F = cell(1,nE); R = [];
        for e = 1 : nE
            [F{e},Ropt] = LoadFronts(fullfile(opt.results,entries{e,1},'Data',entries{e,2}),entries{e,2},opt.problems{p});
            if ~isempty(Ropt), R = Ropt; end
        end
        U = [F{:}];  U = vertcat(U{:});
        if isempty(U) || isempty(R)
            for e = 1 : nE, S.hv{p,e} = zeros(numel(F{e}),1); end
        else
            zmin = min(U,[],1);
            zmax = max(R,[],1);
            bad  = zmax <= zmin + 1e-12;
            zmax(bad) = max(U(:,bad),[],1);
            zmax(zmax <= zmin + 1e-12) = zmin(zmax <= zmin + 1e-12) + 1;
            for e = 1 : nE
                v = zeros(numel(F{e}),1);
                for r = 1 : numel(F{e})
                    v(r) = ExactHV(F{e}{r},zmin,zmax);
                end
                S.hv{p,e} = v;
            end
        end
        for e = 1 : nE
            v = S.hv{p,e};
            S.mean(p,e) = mean(v); S.std(p,e) = std(v);
            S.feasRuns(p,e) = sum(cellfun(@(x)~isempty(x),F{e}));
        end
        % Wilcoxon against the last entry, ranks and best
        ref = S.hv{p,nE};
        for e = 1 : nE-1
            if isempty(S.hv{p,e}) || isempty(ref), continue; end
            if all(S.hv{p,e}==ref(1)) && all(ref==ref(1))
                S.sign(p,e) = '=';
            elseif ranksum(S.hv{p,e},ref) < 0.05
                if median(S.hv{p,e}) > median(ref), S.sign(p,e) = '+'; else, S.sign(p,e) = '-'; end
            else
                S.sign(p,e) = '=';
            end
        end
        S.rank(p,:) = tiedrank(-S.mean(p,:));
        S.best(p,:) = S.mean(p,:) >= max(S.mean(p,:)) - 1e-12 & max(S.mean(p,:)) > 0;
    end
    % Output
    fprintf('\n%-10s',''); fprintf('%16s',opt.names{:}); fprintf('\n');
    for p = 1 : nP
        fprintf('%-10s',opt.problems{p});
        for e = 1 : nE
            fprintf('%10.4f(%d)%c%s',S.mean(p,e),S.feasRuns(p,e),S.sign(p,e),repmat(' ',1,2));
        end
        fprintf('\n');
    end
    fprintf('%-10s','#best');  fprintf('%16d',sum(S.best,1)); fprintf('\n');
    fprintf('%-10s','Avg.rank'); fprintf('%16.2f',mean(S.rank,1)); fprintf('\n');
    fprintf('%-10s','+/-/=');
    for e = 1 : nE-1
        fprintf('%16s',sprintf('%d/%d/%d',sum(S.sign(:,e)=='+'),sum(S.sign(:,e)=='-'),sum(S.sign(:,e)=='=')));
    end
    fprintf('%16s\n','--');
    WriteTables(S,opt);
end

function [F,R] = LoadFronts(folder,alg,prob)
% Feasible nondominated objective vectors of the final population of every run
    F = {}; R = [];
    files = dir(fullfile(folder,sprintf('%s_%s_M*_D*_*.mat',alg,prob)));
    for f = 1 : numel(files)
        tok = regexp(files(f).name,['^',alg,'_',prob,'_M(\d+)_D(\d+)_\d+\.mat$'],'tokens','once');
        if isempty(tok), continue; end
        if isempty(R)
            Pro = feval(prob);
            R   = Pro.optimum;
        end
        data = load(fullfile(folder,files(f).name),'result');
        P    = data.result{end,2};
        B    = P.best;
        if isempty(B)
            F{end+1} = zeros(0,size(R,2)); %#ok<AGROW>
        else
            F{end+1} = B.objs; %#ok<AGROW>
        end
    end
end

function v = ExactHV(F,zmin,zmax)
    if isempty(F), v = 0; return; end
    F = (F - zmin)./(1.1*(zmax - zmin));
    F = F(all(F<=1,2),:);
    if isempty(F), v = 0; return; end
    F = F(NDSort(F,1)==1,:);
    F = unique(F,'rows');
    M = size(F,2);
    if M == 2
        v = HV2(F,[1 1]);
    elseif M == 3
        F = sortrows(F,3); v = 0;
        for k = 1 : size(F,1)
            z1 = 1;
            if k < size(F,1), z1 = F(k+1,3); end
            if z1 > F(k,3)
                v = v + HV2(F(1:k,1:2),[1 1])*(z1-F(k,3));
            end
        end
    else
        error('hv_common supports M <= 3 only.');
    end
end

function v = HV2(F,ref)
    F = sortrows(F,1); v = 0; best = ref(2);
    for k = 1 : size(F,1)
        if F(k,2) < best
            v = v + (ref(1)-F(k,1))*(best-F(k,2));
            best = F(k,2);
        end
    end
end

function n = ShortName(label,alg)
    if strcmp(label,'default')
        n = alg;
    else
        n = strrep(label,'rwtune_','');
    end
end

function WriteTables(S,opt)
    nP = numel(S.problems); nE = numel(S.names);
    C = [{'Problem'},S.names];
    for p = 1 : nP
        row = {S.problems{p}};
        for e = 1 : nE
            row{end+1} = sprintf('%.4e (%.2e)%c [%d]',S.mean(p,e),S.std(p,e),S.sign(p,e),S.feasRuns(p,e)); %#ok<AGROW>
        end
        C(end+1,:) = row; %#ok<AGROW>
    end
    writecell(C,fullfile(opt.results,[opt.tag,'.csv']));
    fid = fopen(fullfile(opt.results,[opt.tag,'.tex']),'w');
    fprintf(fid,'%% generated by hv_common.m; best mean in bold; [k]: runs with feasible solutions\n');
    for p = 1 : nP
        fprintf(fid,'%s',strrep(S.problems{p},'_','-'));
        for e = 1 : nE
            s = sprintf('%.4e\\,(%.2e)',S.mean(p,e),S.std(p,e));
            if S.best(p,e), s = ['\textbf{',s,'}']; end
            if e < nE && S.sign(p,e) ~= ' ', s = [s,'$^{',S.sign(p,e),'}$']; end
            fprintf(fid,' & %s',s);
        end
        fprintf(fid,' \\\\\n');
    end
    fprintf(fid,'\\midrule\n$+/-/=$');
    for e = 1 : nE-1
        fprintf(fid,' & %d/%d/%d',sum(S.sign(:,e)=='+'),sum(S.sign(:,e)=='-'),sum(S.sign(:,e)=='='));
    end
    fprintf(fid,' & -- \\\\\n\\#best'); fprintf(fid,' & %d',sum(S.best,1));
    fprintf(fid,' \\\\\nAvg. rank'); fprintf(fid,' & %.2f',mean(S.rank,1)); fprintf(fid,' \\\\\n');
    fclose(fid);
end
