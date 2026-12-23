function parity_fuzz(modelFile, outputFile, removedGene)
% parity_fuzz  Run the functions of "parity fuzz" on generated models.
%
%   Called by "parity fuzz", which writes modelFile and compares the results with
%   raven-toolbox. outputFile gets, for each model and function, the reactions of the
%   resulting model, or the text of the error. The function is run on every model.
%
%   Usage: parity_fuzz(modelFile, outputFile, removedGene)

functions = struct( ...
    'convertToIrrev', @convertToIrrev, ...
    'sortModel',      @(model) sortModel(model, true), ...
    'expandModel',    @expandModel, ...
    'contractModel',  @contractModel, ...
    'mergeLinear',    @(model) mergeLinear(model, {}), ...
    'removeGenes',    @(model) removeGenes(model, {removedGene}));

oldWarnings = warning('off', 'all');
restore = onCleanup(@() warning(oldWarnings));

specs = asCell(jsondecode(fileread(modelFile)));
results = cell(numel(specs), 1);
names = fieldnames(functions);
for i = 1:numel(specs)
    result = struct();
    for j = 1:numel(names)
        run = functions.(names{j});
        try
            model = buildModel(specs{i}); %#ok<NASGU>
            [~, changed] = evalc('run(model)'); % evalc keeps the messages of the function out of the log
            result.(names{j}) = struct('error', '', 'rxns', {listReactions(changed)});
        catch err
            result.(names{j}) = struct('error', [err.identifier ' ' err.message], 'rxns', {{}});
        end
    end
    results{i} = result;
end

fid = fopen(outputFile, 'w');
fwrite(fid, jsonencode(results), 'char');
fclose(fid);
end

function model = buildModel(spec)
%A RAVEN model from the reactions and metabolites of one generated model
rxns = asCell(spec.rxns);
mets = spec.mets;
nRxns = numel(rxns);
nMets = numel(mets);
get = @(field) reshape(cellfun(@(r) r.(field), rxns, 'UniformOutput', false), [], 1);

model = struct();
model.id = spec.id;
model.name = spec.id;
model.rxns = get('id');
model.mets = {mets.id}';
model.S = sparse(nMets, nRxns);
model.lb = str2double(get('lb'));
model.ub = str2double(get('ub'));
model.rev = double(model.lb < 0 & model.ub > 0); % as readYAMLmodel sets it
model.c = cell2mat(get('c'));
model.b = zeros(nMets, 1);
[model.comps, ~, model.metComps] = unique({mets.comp}', 'stable');
model.compNames = model.comps;
model.rxnNames = model.rxns;
model.grRules = get('rule');
model.genes = spec.genes;
model.rxnGeneMat = sparse(nRxns, numel(model.genes));
model.subSystems = repmat({{''}}, nRxns, 1);
model.metNames = {mets.name}';
model.metFormulas = repmat({'C'}, nMets, 1);
for i = 1:nRxns
    [~, rows] = ismember(rxns{i}.mets, model.mets);
    model.S(rows, i) = rxns{i}.coefs;
    model.rxnGeneMat(i, :) = ismember(model.genes, regexp(model.grRules{i}, 'G\d+', 'match'));
end
end

function rxns = listReactions(model)
%The reactions in the form of the generated models. num2cell keeps a single value a list in JSON
rxns = cell(numel(model.rxns), 1);
for i = 1:numel(rxns)
    [rows, ~, coefs] = find(model.S(:, i));
    rxns{i} = struct('id', model.rxns{i}, 'mets', {model.mets(rows)}, 'coefs', {num2cell(full(coefs))}, ...
        'lb', num2str(model.lb(i), 17), 'ub', num2str(model.ub(i), 17), 'c', full(model.c(i)), ...
        'rule', model.grRules{i});
end
end

function list = asCell(value)
%jsondecode returns a struct array when all elements have the same fields
if iscell(value)
    list = value;
else
    list = num2cell(value);
end
end
