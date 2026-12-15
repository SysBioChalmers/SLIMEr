function reslimer(inputFile, outputFile)
%RESLIMER Add SLIME tracking layer to a restrictive-formulation yeast-GEM.
%
% Reads a restrictive (C) model in YAML format and reconstructs the SLIME
% (D) formulation by adding chain pseudo-metabolites, backbone
% pseudo-metabolites, ISA reactions, SLIME reactions, and pseudo-reactions
% r_4063/r_4065/r_2108/r_4062/r_4064.  Mirrors the companion Python script
% unslimer/reslimer.py.
%
% Usage:
%   reslimer()
%   reslimer(inputFile)
%   reslimer(inputFile, outputFile)
%
% Default input:  ../models/yeast-GEM-restrictive.yml
% Default output: ../models/yeast-GEM-reslimed.yml
%
% Reads registry data from:
%   ../registry/slime_reactions.tsv  (species, chains, SLIME rxn data)
%   ../registry/chain_mets.tsv       (chain pseudo-met IDs/formulas/MWs)
%   ../registry/backbone_c.csv       (class -> [c] backbone met for r_4063)
%
% Requires: RAVEN Toolbox (readYAMLmodel, writeYAMLmodel, removeReactions)

here = fileparts(mfilename('fullpath'));
repo = fileparts(here);

if nargin < 1
    inputFile = fullfile(repo, 'models', 'yeast-GEM-restrictive.yml');
end
if nargin < 2
    outputFile = fullfile(repo, 'models', 'yeast-GEM-reslimed.yml');
end

regDir = fullfile(repo, 'registry');

% -----------------------------------------------------------------------
% Load registry tables
% -----------------------------------------------------------------------
fprintf('Loading registry ...\n');

% chain_mets.tsv: met_id, label, formula, mw_g_per_mmol, role
chainMetsTbl = readtable(fullfile(regDir, 'chain_mets.tsv'), ...
    'FileType','text', 'Delimiter','\t', 'TextType','string');
chainMetsTbl = chainMetsTbl(~strcmp(chainMetsTbl.role, 'aggregate'), :);

% slime_reactions.tsv: rxn_id, class_name, naming_convention, compartment,
%   species_met_id, species_name, species_formula, species_mw_g_per_mmol,
%   backbone_met_id, backbone_stoich, chain_config
slimeTbl = readtable(fullfile(regDir, 'slime_reactions.tsv'), ...
    'FileType','text', 'Delimiter','\t', 'TextType','string');

% backbone_c.csv: class_name, naming_convention, backbone_c_met_id
bbcTbl = readtable(fullfile(regDir, 'backbone_c.csv'), ...
    'FileType','text', 'Delimiter',',', 'TextType','string');

% acyl_pool_rxns.tsv / biomass_class_mw.tsv: written by unslimer, describing the
% formulation-C transformation that has to be undone here.  Absent when the
% input model was produced by an older unslimer.
poolRxnTbl = table();
poolRxnFile = fullfile(regDir, 'acyl_pool_rxns.tsv');
if isfile(poolRxnFile)
    poolRxnTbl = readtable(poolRxnFile, 'FileType','text', ...
        'Delimiter','\t', 'TextType','string');
end
classMwMap = containers.Map('KeyType','char','ValueType','double');
classMwFile = fullfile(regDir, 'biomass_class_mw.tsv');
if isfile(classMwFile)
    classMwTbl = readtable(classMwFile, 'FileType','text', ...
        'Delimiter','\t', 'TextType','string');
    for k = 1:height(classMwTbl)
        classMwMap(char(classMwTbl.class_name(k))) = classMwTbl.mean_species_mw_g_per_mmol(k);
    end
    fprintf('  Read g/mmol factors for %d classes from biomass_class_mw.tsv\n', ...
            classMwMap.Count);
end

% Map: chain_label -> struct(met_id, formula, mw)
chainLabelMap = containers.Map('KeyType','char','ValueType','any');
for k = 1:height(chainMetsTbl)
    chainLabelMap(char(chainMetsTbl.label(k))) = struct( ...
        'met_id',  char(chainMetsTbl.met_id(k)), ...
        'formula', char(chainMetsTbl.formula(k)), ...
        'mw',      chainMetsTbl.mw_g_per_mmol(k));
end

% Maps: class_name -> backbone_c_met_id / naming_convention
bbcMetId = containers.Map('KeyType','char','ValueType','char');
bbcConv  = containers.Map('KeyType','char','ValueType','char');
for k = 1:height(bbcTbl)
    cls = char(bbcTbl.class_name(k));
    bbcMetId(cls) = char(bbcTbl.backbone_c_met_id(k));
    bbcConv(cls)  = char(bbcTbl.naming_convention(k));
end

POSITIONAL_SPHINGO = {'positional','sphingo'};

% -----------------------------------------------------------------------
fprintf('\nLoading %s ...\n', inputFile);
model = readYAMLmodel(inputFile);
fprintf('Model: %s  rxns=%d  mets=%d\n', model.id, numel(model.rxns), numel(model.mets));

% readYAMLmodel drops trailing empty subSystems, which leaves the field shorter
% than the reaction list and makes removeReactions fail on an out-of-range
% delete.  Pad it back before touching any reaction.
if isfield(model, 'subSystems') && numel(model.subSystems) < numel(model.rxns)
    nested = ~isempty(model.subSystems) && iscell(model.subSystems{1});
    for k = numel(model.subSystems)+1 : numel(model.rxns)
        if nested
            model.subSystems{k} = {''};
        else
            model.subSystems{k} = '';
        end
    end
end

biomassCol = find(strcmp(model.rxns, 'r_4041'));

% -----------------------------------------------------------------------
% Step 0. Undo the acyl-CoA pooling that unslimer applied for formulation C.
%         The SLIME layer constrains the acyl distribution through r_4065, so
%         leaving the pools in place would pin it twice.  acyl_pool_rxns.tsv
%         records which specific acyl-CoA each reaction used before pooling,
%         which is what makes the round trip exact.
% -----------------------------------------------------------------------
nRestored = 0; nMissing = 0;
for k = 1:height(poolRxnTbl)
    col  = find(strcmp(model.rxns, char(poolRxnTbl.rxn_id(k))), 1);
    pRow = find(strcmp(model.mets, char(poolRxnTbl.pool_met_id(k))), 1);
    sRow = find(strcmp(model.mets, char(poolRxnTbl.specific_met_id(k))), 1);
    if isempty(col) || isempty(pRow) || isempty(sRow) || model.S(pRow, col) == 0
        nMissing = nMissing + 1;
        continue;
    end
    % readtable types this column as numeric or text depending on its contents
    raw = poolRxnTbl.stoich(k);
    if isnumeric(raw)
        coeff = raw;
    else
        coeff = str2double(raw);
    end
    if ~isfinite(coeff)
        nMissing = nMissing + 1;
        continue;
    end
    model.S(sRow, col) = model.S(sRow, col) + coeff;
    model.S(pRow, col) = model.S(pRow, col) - coeff;
    nRestored = nRestored + 1;
end
poolRxnIds = model.rxns(startsWith(model.rxns, 'r_pool_acyl_'));
if ~isempty(poolRxnIds)
    model = removeReactions(model, poolRxnIds);
    poolRows   = find(startsWith(model.mets, 's_acoa_'));
    stillUsed  = false(size(poolRows));
    for k = 1:numel(poolRows)
        stillUsed(k) = any(model.S(poolRows(k), :) ~= 0);
    end
    nPoolMets = sum(~stillUsed);
    if nPoolMets > 0
        model = removeMets(model, model.mets(poolRows(~stillUsed)));
    end
else
    nPoolMets = 0;
end
if height(poolRxnTbl) > 0
    fprintf('  Un-pooled %d acyl-CoA terms; removed %d pooling rxns and %d pool mets', ...
            nRestored, numel(poolRxnIds), nPoolMets);
    if nMissing > 0
        fprintf(' (%d rows no longer applicable)', nMissing);
    end
    fprintf('\n');
else
    fprintf('  INFO: no acyl_pool_rxns.tsv — model has no acyl-CoA pools to undo\n');
end

% Build nlInfo map: species_full_id -> {bk_full_id, bk_stoich} from drain rxns.
% In the restrictive (C) model the drains of one class are merged into a single
% pooled reaction, which no longer carries the per-species coefficient — that
% comes from the registry instead (species MW == backbone stoich by construction).
regMw = containers.Map('KeyType','char','ValueType','double');
for k = 1:height(slimeTbl)
    if strcmp(slimeTbl.naming_convention(k), "name_lookup")
        regMw(char(slimeTbl.species_met_id(k))) = slimeTbl.species_mw_g_per_mmol(k);
    end
end

nlInfo = containers.Map('KeyType','char','ValueType','any');
for col = 1:numel(model.rxns)
    if ~startsWith(model.rxns{col}, 'r_drain_') && ...
       ~startsWith(model.rxns{col}, 'r_pool_drain_'), continue; end
    sv  = full(model.S(:, col));
    spR = find(sv < 0);
    bkR = find(sv > 0);
    if numel(bkR) ~= 1, continue; end
    for r = spR(:)'
        if numel(spR) == 1
            nlInfo(model.mets{r}) = {model.mets{bkR}, sv(bkR)};
        else
            origId = strtok(model.mets{r}, '[');
            if isKey(regMw, origId)
                nlInfo(model.mets{r}) = {model.mets{bkR}, regMw(origId)};
            end
        end
    end
end

% -----------------------------------------------------------------------
% Step 1. Add chain pseudo-metabolites [c]  (rslm_chain_<orig_id>)
% -----------------------------------------------------------------------
chainMetMap = containers.Map('KeyType','char','ValueType','char');  % orig_id -> full_id

for k = 1:height(chainMetsTbl)
    origId  = char(chainMetsTbl.met_id(k));
    newId   = ['rslm_chain_', origId];
    label   = char(chainMetsTbl.label(k));
    formula = char(chainMetsTbl.formula(k));
    model   = addMet(model, newId, [label, ' chain'], formula, 'c');
    chainMetMap(origId) = newId;
end
fprintf('  Added %d chain pseudo-mets\n', numel(chainMetMap));

% -----------------------------------------------------------------------
% Step 2. Add generic aggregate pseudo-mets (s_3746, s_3747, s_1096)
% -----------------------------------------------------------------------
model = addMet(model, 's_3746', 'lipid backbone', '', 'c');
model = addMet(model, 's_3747', 'lipid chain',    '', 'c');
model = addMet(model, 's_1096', 'lipid',          '', 'c');

s3746Row = find(strcmp(model.mets, 's_3746'));
s3747Row = find(strcmp(model.mets, 's_3747'));
s1096Row = find(strcmp(model.mets, 's_1096'));

% -----------------------------------------------------------------------
% Step 3. Process positional/sphingo classes that are in the biomass
% -----------------------------------------------------------------------
r4063S     = containers.Map('KeyType','double','ValueType','double');  % bb_row -> stoich
r4065Accum = containers.Map('KeyType','double','ValueType','double');  % chain_row -> cum stoich
realBbRows = [];  % rows of real backbone mets to remove from biomass

nSpec = 0; nISA = 0; nSLIME = 0;

classes = unique(slimeTbl.class_name);
for ci = 1:numel(classes)
    cls  = char(classes{ci});
    conv = char(slimeTbl.naming_convention(find(strcmp(slimeTbl.class_name, cls), 1)));
    if ~ismember(conv, POSITIONAL_SPHINGO), continue; end
    if ~isKey(bbcMetId, cls), continue; end

    bkCId  = bbcMetId(cls);
    bkCRow = find(strcmp(model.mets, bkCId));
    if isempty(bkCRow), continue; end

    % unslimer stored this in mmol/gDW; the SLIME layer counts backbones in
    % grams, so the g -> mmol conversion it applied is undone here.
    bmSt = -full(model.S(bkCRow, biomassCol));   % positive
    if isKey(classMwMap, cls)
        bmSt = bmSt * classMwMap(cls);
    end
    if bmSt == 0
        fprintf('  INFO: %s not in biomass — skip\n', cls);
        continue;
    end
    realBbRows(end+1) = bkCRow;

    % Add backbone pseudo-met for this class in [c]
    bbPseudoId = ['rslm_bb_', regexprep(cls, '[^A-Za-z0-9]', '_')];
    model = addMet(model, bbPseudoId, [cls, ' backbone'], '', 'c');
    bbPseudoRow = find(strcmp(model.mets, bbPseudoId));
    r4063S(bbPseudoRow) = bmSt;

    % Process each species in this class
    spTbl = slimeTbl(strcmp(slimeTbl.class_name, cls), :);
    nSp   = height(spTbl);

    for si = 1:nSp
        spOrigId  = char(spTbl.species_met_id(si));
        spComp    = char(spTbl.compartment(si));
        spName    = char(spTbl.species_name(si));
        spFormula = char(spTbl.species_formula(si));
        spMw      = spTbl.species_mw_g_per_mmol(si);

        % Add specific species met in [c]
        model   = addMet(model, ['rslm_sp_', spOrigId], spName, spFormula, 'c');
        spRow   = find(strcmp(model.mets, ['rslm_sp_', spOrigId]));
        nSpec   = nSpec + 1;

        % ISA reaction: real_class_backbone[c] -> specific[c]
        model = addRxn(model, ['rslm_isa_', spOrigId], [spName, ' ISA reaction'], ...
            [bkCRow, spRow], [-1.0, 1.0], 0, 1000);
        nISA = nISA + 1;

        % SLIME reaction: specific -> bb_pseudo + chains
        sMetRows = [spRow, bbPseudoRow];
        sStoichs = [-1.0, spMw];
        [sMetRows, sStoichs] = addChains(char(spTbl.chain_config(si)), ...
            chainMetMap, chainLabelMap, model, sMetRows, sStoichs, ...
            r4065Accum, bmSt, nSp);
        model = addRxn(model, ['rslm_slime_', spOrigId], [spName, ' SLIME rxn'], ...
            sMetRows, sStoichs, 0, 1000);
        nSLIME = nSLIME + 1;
    end
end
fprintf('  Added %d specific species, %d ISA, %d SLIME reactions\n', nSpec, nISA, nSLIME);

% -----------------------------------------------------------------------
% Step 4. Name_lookup classes: replace drain rxns with SLIME rxns
% -----------------------------------------------------------------------
nNL     = 0;
drainRm = {};

nlMask = ~ismember(slimeTbl.naming_convention, POSITIONAL_SPHINGO);
nlClasses = unique(slimeTbl.class_name(nlMask));

for ci = 1:numel(nlClasses)
    cls  = char(nlClasses{ci});
    spTbl = slimeTbl(strcmp(slimeTbl.class_name, cls), :);

    % Biomass stoich: look up [c] backbone met for this class
    bmSt_cls = 0;
    if isKey(bbcMetId, cls)
        bkCId_cls = bbcMetId(cls);
        bkCRow    = find(strcmp(model.mets, bkCId_cls));
        if ~isempty(bkCRow)
            bmSt_cls = -full(model.S(bkCRow, biomassCol));
        end
    end
    nSp_cls = height(spTbl);

    for si = 1:height(spTbl)
        spOrigId  = char(spTbl.species_met_id(si));
        spComp    = char(spTbl.compartment(si));
        spFullId  = spOrigId;
        spName    = char(spTbl.species_name(si));

        if ~isKey(nlInfo, spFullId), continue; end
        info = nlInfo(spFullId);
        bkId = info{1};   % full backbone met ID (may be non-c)
        bkSt = info{2};

        spRow = find(strcmp(model.mets, spFullId));
        bkRow = find(strcmp(model.mets, bkId));
        if isempty(spRow) || isempty(bkRow), continue; end

        sMetRows = [spRow, bkRow];
        sStoichs = [-1.0, bkSt];
        [sMetRows, sStoichs] = addChains(char(spTbl.chain_config(si)), ...
            chainMetMap, chainLabelMap, model, sMetRows, sStoichs, ...
            r4065Accum, bmSt_cls, nSp_cls);

        model = addRxn(model, ['rslm_slime_', spOrigId], [spName, ' SLIME rxn'], ...
            sMetRows, sStoichs, 0, 1000);
        nNL = nNL + 1;

        % Queue the drain this species came through.  A pooled drain serves
        % several species, so only queue it once.
        for col = 1:numel(model.rxns)
            if ~startsWith(model.rxns{col}, 'r_drain_') && ...
               ~startsWith(model.rxns{col}, 'r_pool_drain_'), continue; end
            if model.S(spRow, col) == 0, continue; end
            if ~any(strcmp(drainRm, model.rxns{col}))
                drainRm{end+1} = model.rxns{col}; %#ok<AGROW>
            end
            break;
        end
    end
end
if ~isempty(drainRm)
    model = removeReactions(model, drainRm);
end
fprintf('  Replaced %d drain rxns with %d name-lookup SLIME rxns\n', numel(drainRm), nNL);

% -----------------------------------------------------------------------
% Step 4b. Add name_lookup [c] backbone mets and ergosterol to r_4063
% -----------------------------------------------------------------------
allCls = keys(bbcMetId);
for ci = 1:numel(allCls)
    cls  = allCls{ci};
    conv = bbcConv(cls);
    if ismember(conv, POSITIONAL_SPHINGO), continue; end  % already in r4063S
    bkCId = bbcMetId(cls);
    bkCRow = find(strcmp(model.mets, bkCId));
    if isempty(bkCRow), continue; end
    bmSt = -full(model.S(bkCRow, biomassCol));
    if bmSt <= 0, continue; end
    r4063S(bkCRow) = bmSt;
    realBbRows(end+1) = bkCRow;
end

% -----------------------------------------------------------------------
% Step 5. Add r_4063: backbone mets -> s_3746
% -----------------------------------------------------------------------
r4063Keys   = keys(r4063S);
n4063       = numel(r4063Keys);
r4063Rows   = zeros(1, n4063+1, 'double');
r4063Stoich = zeros(1, n4063+1);
for k = 1:n4063
    r4063Rows(k)   = r4063Keys{k};
    r4063Stoich(k) = -r4063S(r4063Keys{k});   % negative: consumed
end
r4063Rows(end)   = s3746Row;
r4063Stoich(end) = 1.0;
model = addRxn(model, 'r_4063', 'lipid pseudoreaction - backbone', ...
    r4063Rows, r4063Stoich, 0, 1000);
fprintf('  Added r_4063 with %d backbone terms\n', n4063);

% -----------------------------------------------------------------------
% Step 6. Add r_4065: chains -> s_3747
% -----------------------------------------------------------------------
r4065Keys   = keys(r4065Accum);
n4065       = numel(r4065Keys);
r4065Rows   = zeros(1, n4065+1, 'double');
r4065Stoich = zeros(1, n4065+1);
for k = 1:n4065
    r4065Rows(k)   = r4065Keys{k};
    r4065Stoich(k) = -r4065Accum(r4065Keys{k});  % negative: consumed
end
r4065Rows(end)   = s3747Row;
r4065Stoich(end) = 1.0;
model = addRxn(model, 'r_4065', 'lipid pseudoreaction - chains', ...
    r4065Rows, r4065Stoich, 0, 1000);
fprintf('  Added r_4065 with %d chain terms\n', n4065);

% -----------------------------------------------------------------------
% Step 7. Add r_2108 (s_3746 + s_3747 -> s_1096)
%         and exchange reactions r_4062 (s_3746) and r_4064 (s_3747)
% -----------------------------------------------------------------------
model = addRxn(model, 'r_2108', 'lipid pseudoreaction - merge', ...
    [s3746Row, s3747Row, s1096Row], [-1.0, -1.0, 1.0], 0, 1000);
model = addRxn(model, 'r_4062', 'lipid backbone exchange', s3746Row, -1.0, 0, 1000);
model = addRxn(model, 'r_4064', 'lipid chain exchange',    s3747Row, -1.0, 0, 1000);
fprintf('  Added r_4062, r_4064, r_2108\n');

% -----------------------------------------------------------------------
% Step 8. Update biomass: remove class backbone terms, add s_1096 (-1)
% -----------------------------------------------------------------------
realBbRows = unique(realBbRows);
for r = realBbRows
    model.S(r, biomassCol) = 0;
end
model.S(s1096Row, biomassCol) = -1.0;
fprintf('  Biomass: removed %d backbone terms, added s_1096 (-1.0)\n', numel(realBbRows));

% -----------------------------------------------------------------------
% Sanity checks
% -----------------------------------------------------------------------
fprintf('\nResult: %s  rxns=%d  mets=%d\n', model.id, numel(model.rxns), numel(model.mets));
fprintf('  SLIME reactions: %d\n', sum(contains(model.rxnNames, 'SLIME rxn')));
fprintf('  s_1096 in biomass: %g\n', full(model.S(s1096Row, biomassCol)));
nPool = sum(startsWith(model.rxns, 'r_pool_acyl_'));
if nPool == 0
    fprintf('  OK: acyl-CoA pools removed — chains constrained by r_4065 only\n');
else
    fprintf('  WARN: %d acyl-CoA pooling reactions remain\n', nPool);
end

nDrain = sum(startsWith(model.rxns, 'r_drain_')) + ...
         sum(startsWith(model.rxns, 'r_pool_drain_'));
if nDrain == 0
    fprintf('  OK: all drain reactions replaced\n');
else
    fprintf('  WARN: %d drain reactions remain\n', nDrain);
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

function [metRows, stoichs] = addChains(chainCfg, chainMetMap, chainLabelMap, ...
    model, metRows, stoichs, r4065Accum, bmSt, nSp)
%ADDCHAINS Parse chain_config, extend stoich arrays, accumulate r_4065 stoichs.
% chain_config format: "C16:0:1,C18:1:1"  (label:n_copies pairs)
if isempty(chainCfg), return; end
entries = strsplit(chainCfg, ',');
for e = 1:numel(entries)
    parts = strsplit(strtrim(entries{e}), ':');
    if numel(parts) < 3, continue; end
    label   = [parts{1}, ':', parts{2}];    % e.g. 'C16:0'
    nCopies = str2double(parts{3});
    if ~isKey(chainLabelMap, label), continue; end
    cInfo   = chainLabelMap(label);
    origId  = cInfo.met_id;
    if ~isKey(chainMetMap, origId), continue; end
    fullId  = chainMetMap(origId);          % 'rslm_chain_s_3740'
    cRow    = find(strcmp(model.mets, fullId));
    if isempty(cRow), continue; end
    chainSt = nCopies * cInfo.mw;           % stoich for SLIME rxn

    % Add to SLIME reaction stoichs
    existing = find(metRows == cRow, 1);
    if isempty(existing)
        metRows(end+1) = cRow;
        stoichs(end+1) = chainSt;
    else
        stoichs(existing) = stoichs(existing) + chainSt;
    end

    % Accumulate r_4065 (uniform fraction across species in class)
    if bmSt > 0 && nSp > 0
        key = double(cRow);
        if isKey(r4065Accum, key)
            r4065Accum(key) = r4065Accum(key) + (bmSt / nSp) * chainSt;
        else
            r4065Accum(key) = (bmSt / nSp) * chainSt;
        end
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
if isfield(model, 'metCharges'), model.metCharges(n) = 0;   end
if isfield(model, 'metMiriams'), model.metMiriams{n} = [];   end
if isfield(model, 'metSmiles'),  model.metSmiles{n}  = '';   end
if isfield(model, 'metDeltaG'),  model.metDeltaG(n)  = NaN; end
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
if isfield(model, 'grRules'),             model.grRules{n}              = '';  end
if isfield(model, 'rxnNotes'),            model.rxnNotes{n}             = '';  end
if isfield(model, 'rxnReferences'),       model.rxnReferences{n}        = '';  end
if isfield(model, 'rxnConfidenceScores'), model.rxnConfidenceScores(n)  = 0;   end
if isfield(model, 'rxnDeltaG'),           model.rxnDeltaG(n)            = NaN; end
if isfield(model, 'eccodes'),             model.eccodes{n}              = '';  end
if isfield(model, 'subSystems')
    if n > 1 && iscell(model.subSystems{1})
        model.subSystems{n} = {''};
    else
        model.subSystems{n} = '';
    end
end
if isfield(model, 'pwys'),                model.pwys{n}                 = '';  end
if isfield(model, 'rxnMiriams'),          model.rxnMiriams{n}           = [];  end
if isfield(model, 'rxnGeneMat')
    model.rxnGeneMat = [model.rxnGeneMat; sparse(1, numel(model.genes))];
end
end
