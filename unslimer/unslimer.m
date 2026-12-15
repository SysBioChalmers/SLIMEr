function unslimer(inputFile, outputFile)
%UNSLIMER Convert SLIME-formulated (D) yeast-GEM to the restrictive (C) formulation.
%
% Reads a SLIME (D) model in YAML format and produces a restrictive (C)
% model by collapsing chain-specific lipid species into per-(class,
% compartment) backbone pseudo-metabolites, then pooling the acyl chains at
% the measured FAME ratio so that the acyl distribution stays constrained
% (step 6b — without it the output would be permissive/B, not restrictive/C).
% Mirrors the logic of the companion Python script unslimer/unslimer.py.
%
% Usage:
%   unslimer()                      % use default paths
%   unslimer(inputFile)
%   unslimer(inputFile, outputFile)
%
% Default input:  ../../yeast-GEM/model/yeast-GEM.yml
% Default output: ../models/yeast-GEM-restrictive.yml
%
% Requires: RAVEN Toolbox (readYAMLmodel, writeYAMLmodel, removeReactions, removeMets)

here = fileparts(mfilename('fullpath'));  % .../SLIMEr/unslimer
repo = fileparts(here);                  % .../SLIMEr

if nargin < 1
    inputFile = fullfile(repo, '..', 'yeast-GEM', 'model', 'yeast-GEM.yml');
end
if nargin < 2
    outputFile = fullfile(repo, 'models', 'yeast-GEM-restrictive.yml');
end

SLIME_LAYER_RXNS  = {'r_4062','r_4063','r_4064','r_4065','r_2108'};
GENERIC_LAYER_METS = {'s_3746','s_3747','s_1096'};

% Lipid class names that should be collapsed to backbone pseudo-mets
ALL_REPLACE = { ...
    '1-phosphatidyl-1D-myo-inositol', ...
    'sn-2-acyl-1-lysophosphatidylinositol', ...
    'phosphatidyl-L-serine', 'phosphatidylcholine', ...
    'phosphatidylethanolamine', 'phosphatidate', ...
    'phosphatidylglycerol', 'cardiolipin', ...
    'diglyceride', 'triglyceride', ...
    'ceramide', 'inositol-P-ceramide', ...
    'inositol phosphomannosylinositol phosphoceramide', ...
    'mannosylinositol phosphorylceramide', ...
    '1-phosphatidyl-1D-myo-inositol 3,5-bisphosphate', ...
    '1-phosphatidyl-1D-myo-inositol 3-phosphate', ...
    '1-phosphatidyl-1D-myo-inositol 4,5-bisphosphate', ...
    '1-phosphatidyl-1D-myo-inositol 4-phosphate', ...
    '1,2-diacylglycerol 3-diphosphate', 'CDP-diacylglycerol', ...
    'monolysocardiolipin', ...
    'phosphatidyl-N,N-dimethylethanolamine', ...
    'phosphatidyl-N-methylethanolamine' };

NAME_LOOKUP = {'fatty acid','ergosterol ester','long-chain base','long-chain base phosphate'};

NL_BB_NAMES = { ...
    'fatty acid backbone', 'ergosterol ester backbone', ...
    'long-chain base backbone', 'long-chain base phosphate backbone' };

% Acyl chains constrained by r_4065, and the metabolites that carry them.
% Pooling these at their measured molar ratio is what makes the output model
% restrictive (C) rather than permissive (B): every lipid class then draws its
% acyl groups from one distribution instead of choosing chains freely.
CHAIN_LABELS = {'C16:0','C16:1','C18:0','C18:1'};
CHAIN_COA    = { {'palmitoyl-CoA'}, {'palmitoleoyl-CoA','palmitoleoyl-CoA(4-)'}, ...
                 {'stearoyl-CoA'},  {'oleoyl-CoA'} };
% Free fatty acid name -> chain, used to pool the name_lookup drains.  Matched
% as a name suffix (so it also covers e.g. 'ergosteryl oleate'), longest first.
FA_SUFFIX = {'palmitoleate','palmitate','stearate','oleate'};
FA_CHAIN  = {'C16:1',       'C16:0',    'C18:0',    'C18:1' };

% Sort by length descending to avoid prefix collisions in class matching
[~, ord] = sort(cellfun(@numel, ALL_REPLACE), 'descend');
ALL_REPLACE_SORTED = ALL_REPLACE(ord);

% -----------------------------------------------------------------------
fprintf('Loading %s ...\n', inputFile);
model = readYAMLmodel(inputFile);
fprintf('Model: %s  rxns=%d  mets=%d\n', model.id, numel(model.rxns), numel(model.mets));

% -----------------------------------------------------------------------
% Step 1. Build backbone mapping from SLIME reactions
%         Phase 1: parse 'SLIME rxn' reactions
%         Phase 2: scan remaining chain-specific mets
% -----------------------------------------------------------------------

% Identify backbone mets (name contains 'backbone', not generic layer mets)
genericBaseIds = strtok(GENERIC_LAYER_METS, '[');  % already base IDs
isBackbone = contains(model.metNames, 'backbone') & ...
    ~ismember(strtok(model.mets, '['), genericBaseIds);

% Containers for the mapping
sp2bb     = containers.Map('KeyType','char','ValueType','char');  % sp_met_id -> bb_met_id
nlDrains  = containers.Map('KeyType','char','ValueType','any');   % sp_met_id -> {bb_met_id, stoich}
bbForKey  = containers.Map('KeyType','char','ValueType','char');  % 'class|comp' -> bb_met_id
bbFormula = containers.Map('KeyType','char','ValueType','char');  % class_name -> formula

% Pre-populate bbForKey from ALL backbone mets already in the model so that
% Phase 2 reuses existing backbone mets rather than adding duplicates for
% compartments that had backbone mets not referenced by any SLIME reaction.
for i = 1:numel(model.mets)
    if isBackbone(i)
        nm  = model.metNames{i};
        cmp = model.comps{model.metComps(i)};
        cls = strrep(nm, ' backbone', '');
        key = [cls, '|', cmp];
        if ~isKey(bbForKey, key)
            bbForKey(key)  = model.mets{i};
            if ~isKey(bbFormula, cls)
                frm = model.metFormulas{i};
                if ~isempty(frm), bbFormula(cls) = frm; end
            end
        end
    end
end

% Phase 1: parse SLIME reactions
isSlimeRxn = contains(model.rxnNames, 'SLIME rxn');
slimeRxnIdx = find(isSlimeRxn);

for i = 1:numel(slimeRxnIdx)
    col = slimeRxnIdx(i);
    sv  = full(model.S(:, col));

    spIdx = find(sv < 0 & ~strcmp(model.metNames, 'H+'));
    bbIdx = find(sv > 0 & isBackbone);
    if numel(spIdx) ~= 1 || numel(bbIdx) ~= 1
        continue;
    end

    spId   = model.mets{spIdx};
    bbId   = model.mets{bbIdx};
    bbName = model.metNames{bbIdx};
    bbComp = model.comps{model.metComps(bbIdx)};
    bbSt   = sv(bbIdx);
    cls    = strrep(bbName, ' backbone', '');

    sp2bb(spId) = bbId;

    key = [cls, '|', bbComp];
    if ~isKey(bbForKey, key), bbForKey(key) = bbId; end
    if ~isKey(bbFormula, cls)
        frm = model.metFormulas{bbIdx};
        if ~isempty(frm), bbFormula(cls) = frm; end
    end

    if ismember(bbName, NL_BB_NAMES)
        nlDrains(spId) = {bbId, bbSt};
    end
end

% Phase 2: scan remaining chain-specific positional/sphingo mets
newBbMets = struct('id',{},'name',{},'formula',{},'comp',{});
bbCounter = 0;

for i = 1:numel(model.mets)
    metId = model.mets{i};
    if isKey(sp2bb, metId), continue; end  % already mapped

    metName = model.metNames{i};
    metComp = model.comps{model.metComps(i)};

    cls = classOf(metName, ALL_REPLACE_SORTED, NAME_LOOKUP);
    if isempty(cls) || ismember(cls, NAME_LOOKUP), continue; end

    key = [cls, '|', metComp];
    if ~isKey(bbForKey, key)
        bbCounter = bbCounter + 1;
        bbId = sprintf('s_bb%04d', bbCounter);
        frm  = '';
        if isKey(bbFormula, cls), frm = bbFormula(cls); end
        bbForKey(key) = bbId;
        newBbMets(end+1) = struct('id',bbId,'name',[cls,' backbone'],'formula',frm,'comp',metComp);
    end
    sp2bb(metId) = bbForKey(key);
end

nlIds  = keys(nlDrains);
allSp  = keys(sp2bb);
replIds = setdiff(allSp, nlIds);   % positional/sphingo species to replace

fprintf('  SLIME reactions: %d\n', numel(slimeRxnIdx));
fprintf('  Species to replace: %d\n', numel(replIds));
fprintf('  name_lookup drains: %d\n', numel(nlIds));
fprintf('  New backbone mets: %d\n', numel(newBbMets));

% Read biomass lipid stoichs from r_4063 BEFORE modifying model
r4063Col = find(strcmp(model.rxns, 'r_4063'));
sv4063   = full(model.S(:, r4063Col));
bb4063Rows = find(sv4063 < 0);
bm_metIds  = model.mets(bb4063Rows);
bm_stoichs = -sv4063(bb4063Rows);   % positive
fprintf('  Biomass lipid classes (from r_4063): %d\n', numel(bb4063Rows));

% Read the FAME distribution from r_4065 BEFORE removing it — it becomes the
% composition of the acyl-CoA pools in step 6b.  r_4065 coefficients are mass
% fractions (g/gDW) and each SLIME reaction carries the chain MW (g/mmol) as
% its coefficient, so the ratio of the two gives molar amounts.
r4065Col   = find(strcmp(model.rxns, 'r_4065'));
sv4065     = full(model.S(:, r4065Col));
chainRows  = find(sv4065 < 0);
chainLabel = strrep(model.metNames(chainRows), ' chain', '');
chainMolar = zeros(numel(chainRows), 1);
for k = 1:numel(chainRows)
    vals = full(model.S(chainRows(k), slimeRxnIdx));
    pos  = vals(vals > 0);
    if ~isempty(pos)
        chainMolar(k) = -sv4065(chainRows(k)) / pos(1);
    end
end
fprintf('  Chain distribution (from r_4065): ');
for k = 1:numel(chainRows)
    fprintf('%s %.1f%%  ', chainLabel{k}, 100*chainMolar(k)/sum(chainMolar));
end
fprintf('\n');

% Mean species MW per class.  In a SLIME reaction the backbone coefficient is
% the *whole species* MW, so one unit of a backbone pseudo-met is one gram of
% lipid.  Once the species are collapsed the class metabolite is made by
% ordinary reactions and counted in mmol, so the r_4063 coefficients have to be
% divided by this weight to stay the same amount of lipid.
classNames = {}; classSum = []; classN = [];
for j = 1:numel(slimeRxnIdx)
    col  = slimeRxnIdx(j);
    rows = find(model.S(:, col) > 0);
    for rr = rows(:)'
        nm = model.metNames{rr};
        if ~endsWith(nm, ' backbone'), continue; end
        cls = strrep(nm, ' backbone', '');
        idx = find(strcmp(classNames, cls), 1);
        if isempty(idx)
            classNames{end+1} = cls; %#ok<AGROW>
            classSum(end+1)   = 0;   %#ok<AGROW>
            classN(end+1)     = 0;   %#ok<AGROW>
            idx = numel(classNames);
        end
        classSum(idx) = classSum(idx) + full(model.S(rr, col));
        classN(idx)   = classN(idx) + 1;
    end
end
classMW = classSum ./ max(classN, 1);

% -----------------------------------------------------------------------
% Step 2. Add new backbone metabolites
% -----------------------------------------------------------------------
for k = 1:numel(newBbMets)
    bb = newBbMets(k);
    model = addMet(model, bb.id, bb.name, bb.formula, bb.comp);
end
fprintf('  Added %d new backbone mets\n', numel(newBbMets));

% -----------------------------------------------------------------------
% Step 3. Replace chain-specific species in all non-SLIME reactions
% -----------------------------------------------------------------------
slimeRxnIds = model.rxns(isSlimeRxn);
replaced = 0;

for k = 1:numel(replIds)
    spId = replIds{k};
    bbId = sp2bb(spId);
    spRow = find(strcmp(model.mets, spId));
    bbRow = find(strcmp(model.mets, bbId));
    if isempty(spRow) || isempty(bbRow), continue; end

    rxnCols = find(model.S(spRow, :));
    for j = 1:numel(rxnCols)
        c = rxnCols(j);
        if ismember(model.rxns{c}, slimeRxnIds), continue; end
        model.S(bbRow, c) = model.S(bbRow, c) + model.S(spRow, c);
        model.S(spRow, c) = 0;
        replaced = replaced + 1;
    end
end
fprintf('  Stoich replacements: %d\n', replaced);

% -----------------------------------------------------------------------
% Step 3b. Fix backbone-mixed-with-FA reactions
% -----------------------------------------------------------------------
% Collect FA species names (for identifying FA mets in non-c compartments)
faNamesLower = {};
for k = 1:numel(nlIds)
    spId = nlIds{k};
    info = nlDrains(spId);
    bbRow = find(strcmp(model.mets, info{1}));
    if isempty(bbRow), continue; end
    if contains(model.metNames{bbRow}, 'fatty acid')
        spRow = find(strcmp(model.mets, spId));
        if ~isempty(spRow)
            faNamesLower{end+1} = lower(model.metNames{spRow});
        end
    end
end

% All backbone met rows (for detecting backbone-containing reactions)
allBbIds = unique(values(sp2bb));
bbRows   = [];
for k = 1:numel(allBbIds)
    r = find(strcmp(model.mets, allBbIds{k}));
    if ~isempty(r), bbRows(end+1) = r; end
end

faBbComp = containers.Map('KeyType','char','ValueType','char');
faMixN   = 0;

for col = 1:numel(model.rxns)
    if ~any(model.S(bbRows, col)), continue; end  % no backbone met in rxn
    nonzRows = find(model.S(:, col));
    for k = 1:numel(nonzRows)
        r    = nonzRows(k);
        comp = model.comps{model.metComps(r)};
        if strcmp(comp, 'c'), continue; end
        if ~ismember(lower(model.metNames{r}), faNamesLower), continue; end
        % FA met in non-c compartment in a backbone-containing rxn
        if ~isKey(faBbComp, comp)
            bbId = ['s_fa_bb_', comp];
            model = addMet(model, bbId, 'fatty acid backbone', '', comp);
            faBbComp(comp) = bbId;
        end
        bbId  = faBbComp(comp);
        bbRow = find(strcmp(model.mets, bbId));
        model.S(bbRow, col) = model.S(bbRow, col) + model.S(r, col);
        model.S(r, col) = 0;
        faMixN = faMixN + 1;
    end
end
if faMixN > 0
    fprintf('  Fixed %d free-FA occurrences in backbone-mixed rxns\n', faMixN);
else
    fprintf('  No backbone-mixed free-FA reactions found\n');
end

% -----------------------------------------------------------------------
% Step 4. Update biomass (r_4041): remove s_1096; add per-class backbone terms
% -----------------------------------------------------------------------
r4041Col  = find(strcmp(model.rxns, 'r_4041'));
s1096Row  = find(strcmp(strtok(model.mets, '['), 's_1096'));

if ~isempty(s1096Row)
    model.S(s1096Row, r4041Col) = 0;
end
classMwRows = {};
for k = 1:numel(bm_metIds)
    mRow = find(strcmp(model.mets, bm_metIds{k}));
    if isempty(mRow), continue; end
    st = bm_stoichs(k);
    nm = model.metNames{mRow};
    % Name-lookup classes keep their drains, which carry the species MW as
    % their coefficient, so those mets stay gram-scaled.  Ergosterol is a real
    % metabolite and is already in mmol.  Everything else needs g -> mmol.
    if ~any(strcmp(nm, NL_BB_NAMES))
        idx = find(strcmp(classNames, strrep(nm, ' backbone', '')), 1);
        if ~isempty(idx) && classMW(idx) > 0
            st = st / classMW(idx);
            classMwRows(end+1, :) = {strrep(nm, ' backbone', ''), bm_metIds{k}, ...
                                     classMW(idx), classN(idx)}; %#ok<AGROW>
        end
    end
    model.S(mRow, r4041Col) = model.S(mRow, r4041Col) - st;
end
fprintf('  Biomass updated — consuming %d class backbone mets directly\n', numel(bm_metIds));
for k = 1:size(classMwRows, 1)
    fprintf('    %s: g/gDW -> mmol/gDW (/%.4f)\n', classMwRows{k,1}, classMwRows{k,3});
end

% -----------------------------------------------------------------------
% Step 5. Remove SLIME reactions
% -----------------------------------------------------------------------
model = removeReactions(model,model.rxns(isSlimeRxn));
fprintf('  Removed %d SLIME reactions\n', sum(isSlimeRxn));

% -----------------------------------------------------------------------
% Step 6. Add drain reactions for name_lookup species
% -----------------------------------------------------------------------
nAdded = 0;
for k = 1:numel(nlIds)
    spId  = nlIds{k};
    info  = nlDrains(spId);
    bbId  = info{1};
    bbSt  = info{2};
    spRow = find(strcmp(model.mets, spId));
    bbRow = find(strcmp(model.mets, bbId));
    if isempty(spRow) || isempty(bbRow), continue; end
    spBase = strtok(spId, '[');
    rxnId  = ['r_drain_', spBase];
    rxnName = [model.metNames{spRow}, ' drain to ', model.metNames{bbRow}];
    model = addRxn(model, rxnId, rxnName, [spRow, bbRow], [-1.0, bbSt], 0, 1000);
    nAdded = nAdded + 1;
end
fprintf('  Added %d drain reactions for name-lookup species\n', nAdded);

% -----------------------------------------------------------------------
% Step 6b. Pool the acyl chains -> formulation C
%
% Collapsing the species is only half of C.  With the chain layer gone and
% nothing put in its place the acyl distribution is a free variable, which is
% the permissive (B) formulation.  This restores the constraint the way iYali
% does: a generic acyl-CoA per compartment fed by a fixed-ratio pooling
% reaction, with the acylation reactions rewired onto it, plus one pooled drain
% per name-lookup class.  The transformation is written to registry/acyl_pool*.tsv
% so reslimer.m can reverse it.
% -----------------------------------------------------------------------
acylRow = []; acylLab = {};
for k = 1:numel(CHAIN_LABELS)
    if ~any(strcmp(chainLabel, CHAIN_LABELS{k})), continue; end
    for n = 1:numel(CHAIN_COA{k})
        hits = find(strcmp(model.metNames, CHAIN_COA{k}{n}));
        acylRow = [acylRow; hits(:)];                                  %#ok<AGROW>
        acylLab = [acylLab; repmat(CHAIN_LABELS(k), numel(hits), 1)];  %#ok<AGROW>
    end
end
acylComp = cell(size(acylRow));
for k = 1:numel(acylRow)
    acylComp{k} = model.comps{model.metComps(acylRow(k))};
end

isBb    = endsWith(model.metNames, ' backbone');
isDrain = startsWith(model.rxns, 'r_drain_');

% Reactions where an acyl-CoA meets a lipid-class backbone.  Both directions
% count: a reversible acyltransferase run backwards releases acyl-CoA, and that
% release must follow the same distribution.
targetCols = [];
for col = 1:numel(model.rxns)
    if isDrain(col), continue; end
    rows = find(model.S(:, col) ~= 0);
    if ~any(ismember(rows, acylRow)), continue; end
    if ~any(isBb(rows)), continue; end
    targetCols(end+1) = col; %#ok<AGROW>
end

poolRows = {}; rxnRows = {};
poolRowFor = containers.Map('KeyType', 'char', 'ValueType', 'double');
targetComps = unique(acylComp(ismember(acylRow, find(any(model.S(:, targetCols) ~= 0, 2)))));
for ci = 1:numel(targetComps)
    comp  = targetComps{ci};
    sel   = strcmp(acylComp, comp);
    [ulab, ia] = unique(acylLab(sel), 'stable');
    rowsC = acylRow(sel); rowsC = rowsC(ia);
    if numel(ulab) < 2
        fprintf('  NOTE: [%s] carries only %s — left unpooled\n', comp, strjoin(ulab, ', '));
        continue;
    end
    fr = zeros(numel(ulab), 1);
    for k = 1:numel(ulab)
        fr(k) = chainMolar(strcmp(chainLabel, ulab{k}));
    end
    fr = fr / sum(fr);

    poolId = ['s_acoa_', comp];
    model  = addMet(model, poolId, 'acyl-CoA', '', comp);
    pRow   = numel(model.mets);
    poolRowFor(comp) = pRow;
    model  = addRxn(model, ['r_pool_acyl_', comp], ['acyl-CoA pool (', comp, ')'], ...
                    [rowsC(:); pRow], [-fr(:); 1.0], -1000, 1000);

    fprintf('  Pooled acyl-CoA in [%s]:', comp);
    for k = 1:numel(ulab)
        fprintf(' %s %.4f', ulab{k}, fr(k));
        poolRows(end+1, :) = {poolId, comp, ulab{k}, model.mets{rowsC(k)}, ...
                              model.metNames{rowsC(k)}, fr(k)}; %#ok<AGROW>
    end
    if numel(ulab) < numel(chainLabel)
        fprintf('  (renormalised — %d of %d chains present)', numel(ulab), numel(chainLabel));
    end
    fprintf('\n');
end

% Rewire the acylation reactions onto the pools
nSwap = 0;
for t = targetCols
    hits = intersect(find(model.S(:, t) ~= 0), acylRow);
    for rr = hits(:)'
        comp = model.comps{model.metComps(rr)};
        if ~isKey(poolRowFor, comp), continue; end
        pRow  = poolRowFor(comp);
        coeff = full(model.S(rr, t));
        model.S(pRow, t) = model.S(pRow, t) + coeff;
        model.S(rr, t)   = 0;
        rxnRows(end+1, :) = {model.rxns{t}, ['s_acoa_', comp], model.mets{rr}, coeff}; %#ok<AGROW>
        nSwap = nSwap + 1;
    end
end
fprintf('  Rewired %d acyl-CoA terms in %d reactions onto the pools\n', nSwap, numel(targetCols));

% Pool the name-lookup drains that differ only in acyl chain
drainCols = find(startsWith(model.rxns, 'r_drain_'));
grpProd = []; grpCols = {}; grpSubs = {}; grpLabs = {}; grpSt = {};
for c = drainCols(:)'
    subs = find(model.S(:, c) < 0);
    prod = find(model.S(:, c) > 0);
    if numel(subs) ~= 1 || numel(prod) ~= 1, continue; end
    lab = '';
    for k = 1:numel(FA_SUFFIX)
        if endsWith(lower(model.metNames{subs}), FA_SUFFIX{k})
            lab = FA_CHAIN{k}; break;
        end
    end
    if isempty(lab) || ~any(strcmp(chainLabel, lab)), continue; end
    g = find(grpProd == prod, 1);
    if isempty(g)
        grpProd(end+1) = prod; grpCols{end+1} = []; grpSubs{end+1} = []; %#ok<AGROW>
        grpLabs{end+1} = {}; grpSt{end+1} = []; g = numel(grpProd);      %#ok<AGROW>
    end
    grpCols{g}(end+1) = c;
    grpSubs{g}(end+1) = subs;
    grpLabs{g}{end+1} = lab;
    grpSt{g}(end+1)   = full(model.S(prod, c));
end

drainsToRemove = {};
for g = 1:numel(grpProd)
    if numel(grpCols{g}) < 2, continue; end
    fr = zeros(numel(grpLabs{g}), 1);
    for k = 1:numel(grpLabs{g})
        fr(k) = chainMolar(strcmp(chainLabel, grpLabs{g}{k}));
    end
    fr    = fr / sum(fr);
    pRow  = grpProd(g);
    model = addRxn(model, ['r_pool_drain_', model.mets{pRow}], ...
                   [model.metNames{pRow}, ' pooled drain'], ...
                   [grpSubs{g}(:); pRow], [-fr(:); sum(fr(:) .* grpSt{g}(:))], 0, 1000);
    drainsToRemove = [drainsToRemove; model.rxns(grpCols{g})]; %#ok<AGROW>
    fprintf('  Pooled %d drains into r_pool_drain_%s (%s)\n', ...
            numel(grpCols{g}), model.mets{pRow}, model.metNames{pRow});
end
if ~isempty(drainsToRemove)
    model = removeReactions(model, drainsToRemove);
end

% Record the transformation for reslimer.m
regDir = fullfile(repo, 'registry');
if ~exist(regDir, 'dir'), mkdir(regDir); end
fid = fopen(fullfile(regDir, 'acyl_pool.tsv'), 'w');
fprintf(fid, 'pool_met_id\tcompartment\tchain_label\tspecific_met_id\tspecific_name\tmolar_fraction\n');
for k = 1:size(poolRows, 1)
    fprintf(fid, '%s\t%s\t%s\t%s\t%s\t%.8f\n', poolRows{k, 1:5}, poolRows{k, 6});
end
fclose(fid);
fid = fopen(fullfile(regDir, 'acyl_pool_rxns.tsv'), 'w');
fprintf(fid, 'rxn_id\tpool_met_id\tspecific_met_id\tstoich\n');
for k = 1:size(rxnRows, 1)
    fprintf(fid, '%s\t%s\t%s\t%.10g\n', rxnRows{k, 1:3}, rxnRows{k, 4});
end
fclose(fid);
fid = fopen(fullfile(regDir, 'biomass_class_mw.tsv'), 'w');
fprintf(fid, 'class_name\tmet_id\tmean_species_mw_g_per_mmol\tn_species\n');
for k = 1:size(classMwRows, 1)
    fprintf(fid, '%s\t%s\t%.8f\t%d\n', classMwRows{k, 1:2}, classMwRows{k, 3}, classMwRows{k, 4});
end
fclose(fid);
fprintf('  Wrote registry/acyl_pool.tsv (%d), acyl_pool_rxns.tsv (%d), biomass_class_mw.tsv (%d)\n', ...
        size(poolRows, 1), size(rxnRows, 1), size(classMwRows, 1));

% -----------------------------------------------------------------------
% Step 7. Remove SLIME-layer pseudo-reactions
% -----------------------------------------------------------------------
layerToRm = intersect(model.rxns, SLIME_LAYER_RXNS);
model = removeReactions(model,layerToRm);
fprintf('  Removed %d SLIME-layer pseudo-reactions\n', numel(layerToRm));

% -----------------------------------------------------------------------
% Step 8. Remove orphaned chain-specific species mets
% -----------------------------------------------------------------------
orphaned = {};
replIdsCurrent = intersect(keys(sp2bb), model.mets);
for k = 1:numel(replIdsCurrent)
    spId = replIdsCurrent{k};
    if ismember(spId, nlIds), continue; end  % keep name_lookup
    r = find(strcmp(model.mets, spId));
    if ~isempty(r) && ~any(model.S(r, :))
        orphaned{end+1} = spId;
    end
end
model = removeMets(model, orphaned);
fprintf('  Removed %d orphaned specific-species mets\n', numel(orphaned));

% -----------------------------------------------------------------------
% Step 9. Remove chain pseudo-mets and generic layer mets
% -----------------------------------------------------------------------
isChain = cellfun(@(n) ~isempty(regexp(n, '^C\d+:\d+ chain$', 'once')), model.metNames) & ...
    strcmp(model.comps(model.metComps), 'c');
chainIds = model.mets(isChain);

genericIds = {};
for k = 1:numel(GENERIC_LAYER_METS)
    hits = model.mets(startsWith(model.mets, GENERIC_LAYER_METS{k}));
    genericIds = [genericIds; hits(:)];
end

model = removeMets(model, [chainIds; genericIds]);
fprintf('  Removed %d chain/generic pseudo-mets\n', numel(chainIds)+numel(genericIds));

% -----------------------------------------------------------------------
% Step 10. Rename backbone mets: strip " backbone" suffix
% -----------------------------------------------------------------------
renamed = 0;
for i = 1:numel(model.metNames)
    if endsWith(model.metNames{i}, ' backbone')
        model.metNames{i} = model.metNames{i}(1:end-9);
        renamed = renamed + 1;
    end
end
fprintf('  Renamed %d backbone mets\n', renamed);

% -----------------------------------------------------------------------
% Sanity checks
% -----------------------------------------------------------------------
fprintf('\nResult: %s  rxns=%d  mets=%d\n', model.id, numel(model.rxns), numel(model.mets));
n = sum(contains(model.rxnNames, 'SLIME rxn'));
if n == 0
    fprintf('  OK: No SLIME reactions remain\n');
else
    fprintf('  WARN: %d SLIME reactions remain\n', n);
end
still = find(cellfun(@(n) ~isempty(classOf(n, ALL_REPLACE_SORTED, NAME_LOOKUP)), model.metNames));
if isempty(still)
    fprintf('  OK: No chain-specific lipid mets remain\n');
else
    fprintf('  WARN: %d chain-specific mets remain\n', numel(still));
end

% -----------------------------------------------------------------------
outDir = fileparts(outputFile);
if ~isempty(outDir) && ~exist(outDir, 'dir')
    mkdir(outDir);
end
fprintf('\nWriting %s ...\n', outputFile);
writeYAMLmodel(model, outputFile);
fprintf('Done.\n');
end


% =========================================================================
% Local helper functions
% =========================================================================

function cls = classOf(metName, allClasses, nlClasses)
%CLASSOF Return lipid class if met name is a chain-specific positional/sphingo met.
cls = '';
if isempty(metName) || contains(metName, 'backbone'), return; end
% Must have positional or sphingo chain annotation
hasPos    = ~isempty(regexp(metName, '\(\d-\d+:\d+', 'once'));
hasSphingo = ~isempty(regexp(metName, '\(C\d+\)', 'once'));
if ~hasPos && ~hasSphingo, return; end
% Strip chain spec to get base class name
base = regexprep(metName, '\s*\(.*', '');
base = strtrim(base);
for k = 1:numel(allClasses)
    if strcmp(base, allClasses{k})
        cls = allClasses{k};
        return;
    end
end
end


function model = addMet(model, baseId, metName, formula, comp)
%ADDMET Extend model with one new metabolite.
compIdx = find(strcmp(model.comps, comp), 1);
if isempty(compIdx)
    model.comps{end+1}     = comp;
    model.compNames{end+1} = comp;
    compIdx = numel(model.comps);
end
n = numel(model.mets) + 1;
model.mets{n}        = baseId;
model.metNames{n}    = metName;
model.metFormulas{n} = formula;
model.metComps(n)    = compIdx;
model.b(n)           = 0;
model.S              = [model.S; sparse(1, numel(model.rxns))];
if isfield(model, 'metCharges'),  model.metCharges(n)  = 0;   end
if isfield(model, 'metMiriams'),  model.metMiriams{n}  = [];   end
if isfield(model, 'metSmiles'),   model.metSmiles{n}   = '';   end
if isfield(model, 'metDeltaG'),   model.metDeltaG(n)   = NaN; end
end


function model = addRxn(model, rxnId, rxnName, metRows, stoichs, lb, ub)
%ADDRXN Extend model with one new reaction.
n = numel(model.rxns) + 1;
model.rxns{n}     = rxnId;
model.rxnNames{n} = rxnName;
model.lb(n) = lb;
model.ub(n) = ub;
model.c(n)  = 0;
model.rev(n) = lb < 0;
model.S = [model.S, sparse(numel(model.mets), 1)];
for k = 1:numel(metRows)
    model.S(metRows(k), n) = stoichs(k);
end
if isfield(model, 'grRules'),           model.grRules{n}            = '';   end
if isfield(model, 'rxnNotes'),          model.rxnNotes{n}           = '';   end
if isfield(model, 'rxnReferences'),     model.rxnReferences{n}      = '';   end
if isfield(model, 'rxnConfidenceScores'), model.rxnConfidenceScores(n) = 0;   end
if isfield(model, 'rxnDeltaG'),          model.rxnDeltaG(n)          = NaN; end
if isfield(model, 'eccodes'),           model.eccodes{n}             = '';   end
if isfield(model, 'subSystems')
    if n > 1 && iscell(model.subSystems{1})
        model.subSystems{n} = {''};
    else
        model.subSystems{n} = '';
    end
end
if isfield(model, 'pwys'),              model.pwys{n}               = '';   end
if isfield(model, 'rxnMiriams'),        model.rxnMiriams{n}         = [];   end
if isfield(model, 'rxnGeneMat')
    model.rxnGeneMat = [model.rxnGeneMat; sparse(1, numel(model.genes))];
end
end
