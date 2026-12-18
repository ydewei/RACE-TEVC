function best_table(Sigd,Shv,varargin)
%BEST_TABLE  Best-performing algorithm on every problem (Reviewer 3, comment 5)
%
%   Sm = summarize_results('default',{'CMOEA2S','DVCEA','PRCEA','CMOEAAOP','APSEA','RACE'},'tag','main');
%   best_table(Sm,Sm)                         % IGD+ and HV from the same summary
%
%   Uses S.table.IGDp.best and S.table.HV.best computed by summarize_results
%   (fewer invalid runs first, then the better mean). For every problem the
%   algorithm(s) with the best mean IGD+ and the best mean HV are listed, and
%   the total number of best results of every algorithm is given in the last
%   rows. The LaTeX rows of Table S-XII are written to
%   <results>/default/best_per_problem.tex.
%
%   Name-value option: 'file' (default Experiments/Results/default/best_per_problem.tex)

    here = fileparts(mfilename('fullpath'));
    opt  = struct('file',fullfile(here,'Results','default','best_per_problem.tex'));
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    algs  = strrep(Sigd.algs,'CMOEA','CMOEA-');
    BI    = Sigd.table.IGDp.best;
    BH    = Shv.table.HV.best;
    probs = strrep(Sigd.problems,'_','-');
    lines = {};
    fprintf('\n%-12s %-28s %-28s\n','Problem','Best IGD+','Best HV');
    for p = 1 : numel(probs)
        a = strjoin(algs(BI(p,:)),', ');
        b = strjoin(algs(BH(p,:)),', ');
        fprintf('%-12s %-28s %-28s\n',probs{p},a,b);
        lines{end+1} = sprintf('%s & %s & %s \\\\',probs{p},a,b); %#ok<AGROW>
    end
    nI = sum(BI,1); nH = sum(BH,1);
    fprintf('\n%-12s','#best');   fprintf('%12s',algs{:}); fprintf('\n');
    fprintf('%-12s','IGD+');      fprintf('%12d',nI); fprintf('\n');
    fprintf('%-12s','HV');        fprintf('%12d',nH); fprintf('\n');
    lines{end+1} = '\midrule';
    lines{end+1} = sprintf('\\multicolumn{3}{l}{\\#best IGD$^{+}$: %s} \\\\', ...
        strjoin(arrayfun(@(i)sprintf('%s %d',algs{i},nI(i)),1:numel(algs),'UniformOutput',false),', '));
    lines{end+1} = sprintf('\\multicolumn{3}{l}{\\#best HV: %s} \\\\', ...
        strjoin(arrayfun(@(i)sprintf('%s %d',algs{i},nH(i)),1:numel(algs),'UniformOutput',false),', '));
    fid = fopen(opt.file,'w');
    fprintf(fid,'%s\n',lines{:});
    fclose(fid);
end
