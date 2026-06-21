function unslimer(inputFile, outputFile)
%UNSLIMER Convert SLIME-formulated (D) yeast-GEM to the restrictive (C) formulation.
%
% Reads a SLIME (D) model in YAML format and produces a restrictive (C)
% model by collapsing chain-specific lipid species into per-(class,
% compartment) backbone pseudo-metabolites.  Mirrors the logic of the
% companion Python script unslimer/unslimer.py.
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
for k = 1:numel(bm_metIds)
    mRow = find(strcmp(model.mets, bm_metIds{k}));
    if isempty(mRow), continue; end
    model.S(mRow, r4041Col) = model.S(mRow, r4041Col) - bm_stoichs(k);
end
fprintf('  Biomass updated — consuming %d class backbone mets directly\n', numel(bm_metIds));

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
