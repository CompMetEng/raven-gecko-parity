function results = metanetx_ids_smallyeast(ctx)
% MATLAB side of the MetaNetX scenario.

inputs = ctx.inputs;
folder = tempname;
mkdir(folder);
cleanUp = onCleanup(@() rmdir(folder, 's'));
ref = loadMNXref('version', 'toy', 'sourceDir', char(inputs.matlab_tables), 'dataDir', folder);
model = readYAMLmodel(inputs.model);
ids = {'C00031'; 'C00186'; 'C99999'};
translated = mapIDsViaMNXref('mets', ids, 'kegg.compound', 'metanetx.chemical', 'mnxref', ref);

[mapped, kegg] = mapKEGGToModel(model, 'keggModel', readYAMLmodel(inputs.kegg_model), 'mnxref', ref);
[~, report] = assignMetaNetXIDs(model, 'write', true, 'mnxref', ref);
results.translated = cellfun(@(found) strjoin(found(:)', ';'), translated(:)', 'UniformOutput', false);
columns = {'id', 'status', 'detail', 'proposed', 'newId', 'candidates', 'evidence'};
names = {'id', 'status', 'detail', 'proposed', 'new_id', 'candidates', 'evidence'};
results.metabolites = rows(report.mets, columns, names);
results.reactions = rows(report.rxns, columns, names);
results.kegg_metabolites = rows(kegg.mets, ...
    {'id', 'status', 'modelMet', 'evidence', 'candidates', 'nReactions'}, ...
    {'id', 'status', 'model_id', 'evidence', 'candidates', 'n_reactions'});
results.kegg_reactions = rows(kegg.rxns, ...
    {'id', 'status', 'detail', 'matches', 'unmapped', 'compartments', 'balance', 'equation', 'missingGenes'}, ...
    {'id', 'status', 'detail', 'matches', 'unmapped', 'compartments', 'balance', 'equation', 'missing_genes'});
[~, order] = sort(mapped.rxns);
results.mapped_reactions = cell(1, numel(order));
for i = 1:numel(order)
    r = order(i);
    results.mapped_reactions{i} = struct('id', mapped.rxns{r}, ...
        'metabolites', {reshape(sort(mapped.mets(mapped.S(:, r) ~= 0)), 1, [])}, ...
        'sum', full(sum(abs(mapped.S(:, r)))), ...
        'genes', {reshape(sort(mapped.genes(mapped.rxnGeneMat(r, :) ~= 0)), 1, [])});
end
end


function records = rows(tableIn, columns, names)
tableIn = tableIn(:, columns);
tableIn.Properties.VariableNames = names;
tableIn = sortrows(tableIn, 'id');
records = num2cell(table2struct(tableIn))';
end
