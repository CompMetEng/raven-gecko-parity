function results = shared_accession_ectestgem(ctx)
% MATLAB side of the scenario on genes that share a UniProt accession; see scenario.yml.

project = tempname;
copyfile(ctx.inputs.fixture_dir, project);
cleanup = onCleanup(@() rmdir(project, 's'));
fid = fopen(fullfile(project, 'data', 'uniprot.tsv'), 'w');
fprintf(fid, '%s\n', ctx.inputs.uniprot{:});
fclose(fid);
adapter = ModelAdapterManager.getAdapter(ctx.inputs.adapter_matlab);
adapter.params.path = project;
adapter.params.convGEM = fullfile(project, 'models', 'testModel.xml');

names = {'full', 'light'};
for k = 1:2
    model = conventional(adapter);
    ecModel = makeEcModel(model, k == 2, adapter);
    ecModel.ec.kcat(:) = ctx.inputs.kcat;
    ecModel = applyKcatConstraints(ecModel);
    out.built = summary(ecModel);

    small = changeGrRules(conventional(adapter), {'R2'}, {'G3'}, true);
    small = deleteUnusedGenes(small);
    subset = getSubsetEcModel(ecModel, small);

    state = warning('off', 'mergeSharedEnzymes:merged');
    merged = mergeSharedEnzymes(splitP1(ecModel));
    warning(state);
    out.merged = summary(merged);
    out.subset = summary(subset);
    results.(names{k}) = out;
end
end


function model = conventional(adapter)
model = loadConventionalGEM('modelAdapter', adapter);
model = changeGrRules(model, {'R2'; 'R3'}, {'G1 and G2 or G3'; 'G2'}, true);
end


function model = splitP1(model)
% Gives the enzyme P1 one entry per gene, each with one copy where it had two.
ec = model.ec;
j = find(strcmp(ec.enzymes, 'P1'));
order = [1:numel(ec.enzymes), j];
for f = {'enzymes', 'genes', 'sequence', 'mw', 'concs'}
    ec.(f{1}) = ec.(f{1})(order);
end
ec.genes{j} = 'G1';
ec.genes{end} = 'G2';
ec.rxnEnzMat = ec.rxnEnzMat(:, order);
two = ec.rxnEnzMat(:, j) == 2;
ec.rxnEnzMat(two, j) = 1;
ec.rxnEnzMat(:, end) = two;
model.ec = ec;
end


function out = summary(model)
ec = model.ec;
[~, order] = sort(strcat(ec.enzymes(:), char(1), ec.genes(:)));
enzymes = cell(1, numel(order));
for k = 1:numel(order)
    i = order(k);
    enzymes{k} = struct('enzyme', ec.enzymes{i}, 'genes', ec.genes{i}, 'mw', double(ec.mw(i)));
end
out.enzymes = enzymes;
out.coupling = pairs(ec.rxnEnzMat, ec.rxns, ec.enzymes, {'reaction', 'enzyme', 'copies'});
out.stoichiometry = pairs(model.S.', model.rxns, model.mets, {'reaction', 'metabolite', 'coefficient'});
out.genes = reshape(sort(model.genes(:)), 1, []);
end


function out = pairs(matrix, rowIds, colIds, names)
% Non-zero entries as records, sorted on the row and column id.
[rows, cols, values] = find(matrix);
keys = cell(numel(rows), 1);
for k = 1:numel(rows)
    keys{k} = [rowIds{rows(k)} char(1) colIds{cols(k)}];
end
[~, order] = sort(keys);
out = cell(1, numel(order));
for k = 1:numel(order)
    i = order(k);
    out{k} = struct(names{1}, rowIds{rows(i)}, names{2}, colIds{cols(i)}, names{3}, full(double(values(i))));
end
end
