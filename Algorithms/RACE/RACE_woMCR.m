classdef RACE_woMCR < RACE
% <2026> <multi/many> <real/integer> <constrained/none>
% RACE without multi-layer constraint-region cooperation (ablation)
% tau    --- 0.3 --- Softmax temperature of behavior scheduling, Eq. (III.10)
% lambda --- 0.5 --- Weight of historical utility, Eq. (III.10)
% eta    --- 0.3 --- Update rate of behavior utility, Eq. (III.9)
% alpha  --- 0.5 --- Weight of infeasibility in the feasibility demand, Eq. (III.8)
% beta   --- 0.5 --- Weight of feasibility in the convergence demand, Eq. (III.8)
% gamma  --- 0.5 --- Weight of activation frequency in constraint criticality, Eq. (III.13)
% rC     --- 0.5 --- Ratio of critical constraints, L_c = ceil(rC*L), Eq. (III.14)
% xi     --- 0.5 --- Quantile level of the adaptive boundary threshold, Eq. (III.16)
% zeta   --- 0.3 --- Update rate of the relation estimates, Eqs. (III.28)-(III.29)
% thetaO --- 0.7 --- Quantile level of objective-related variables, Eq. (III.31)
% thetaC --- 0.7 --- Quantile level of constraint-related variables, Eq. (III.31)
% Fmin   --- 1.0 --- Minimum perturbation factor, Eq. (III.37)
% Fmax   --- 1.0 --- Maximum perturbation factor (also the diversity scale)
% operator --- 1 --- Variation operator in Eq. (III.36) (1. DE-type differential perturbation 2. GA-type SBX)
% adaptive --- 1 --- Progress-adaptive search (1. on: elite guidance of b^c and stagnation-driven diversity 0. off)
% reverse --- 1 --- Reversed exploration of infeasible regions when infeasibility stagnates (1. on 0. off)
% CR     --- 0.5 --- Crossover rate in the subspace (DE only); initial mean when adaptCR = 1
% adaptCR --- 1 --- Success-history adaptation of CR (1. on 0. off: fixed CR)
% Iobj   --- 1 --- Selection in R^I (1. SPEA2 on objectives only 0. search potential of the original manuscript)

%--------------------------------------------------------------------------
% Ablation variant of RACE: parents are chosen from the whole population by tournament on the
% SPEA2 fitness with constrained dominance, and the next population is
% selected by SPEA2 environmental selection with constrained dominance
% instead of Algorithm 2. All other components and parameters are identical to RACE.
%--------------------------------------------------------------------------

    methods(Access = protected)
        function Comp = Components(obj)
            Comp = Components@RACE(obj);
            Comp.MCR = false;
        end
    end
end
