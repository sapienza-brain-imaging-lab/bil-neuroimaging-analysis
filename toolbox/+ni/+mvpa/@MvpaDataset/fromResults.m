function this = fromResults (this, results, options)
	if ~isscalar(results) || ~isa(results.glm, 'ni.glm.fmri.FmriGlm')
		log.error('DATA should be a scalar results object from an fMRI analysis.');
	end
	this.numObservations = results.designMatrix.numRows;
	this.numElements = results.space.dim;
	[predictors, this.labels, labelIndices] = conditions_of_interest(results, options);
	[this.labelIndices, columns, this.foldIndices] = find_condition_columns(results.designMatrix, predictors, labelIndices);
	this.numFolds = max(this.foldIndices);
	if this.numFolds == 1 && options.autofold	% Single run: folds correspond to repetitions
		[this.foldIndices, this.numFolds] = automatic_folding(this.labelIndices);
	end
	this.hasDataset = true;
	this.dataset = betasDataset(results, this.labels(this.labelIndices), columns);
	this.hasResidualDataset = true;
	this.prResiduals = residualsDataset(results);

	% Share the degrees of freedom among the residuals of each run
	numRows = arrayfun(@(x)x.dim(1), this.prResiduals);
	this.df = results.erdf * numRows / sum(numRows);
end

function [predictors, labels, labelIndices] = conditions_of_interest (results, options)
	if isfield(options, 'labels') && ~isempty(options.labels)
		if size(options.labels,1) > 1 && size(options.labels,2) == 2
			predictors = options.labels(:,1);
			labels = options.labels(:,2);
			[labels,~,labelIndices] = unique(labels, 'sort');
			labelIndices = labelIndices';
		elseif isvector(options.labels)
			predictors = options.labels(:);
			labels = predictors;
			labelIndices = 1:length(labels);
		else
			log.error('LABELS must be a vector of conditions or a two-column matrix with one condition per row.');
		end
		if length(unique(predictors)) < length(predictors)
			log.error('LABELS must contain unique values.')
		end
	else
		predictors = results.glm.paradigm.condition;
		predictors = string([predictors([predictors.ofInterest]).name]);
		predictors = sort(predictors);
		labels = predictors;
		labelIndices = 1:length(labels);
	end
end

function [labelIndices, columns, foldIndices] = find_condition_columns (dm, predictors, labelIndices)
	% Given a design matrix and K predictor names, and a corresponding
	% K-length vector of label indices to be assigned to each predictor,
	% this function returns three column arrays with one element for each
	% relevant column of the design matrix, containing:
	% - the index of the label to be given to the column
	% - the index of the column
	% - the fold corresponding to that column

	% Find conditions of interest in the design matrix
	[~, columns] = findPredictors(dm, predictors);
	missingPredictor = cellfun(@isempty, columns);
	if any(missingPredictor)
		log.error("Cannot create an MVPA dataset: condition %s is missing.", predictors(find(missingPredictor, 1)));
	end
	numEffects = unique(cellfun(@(x)max(x(2,:)), columns));
	if ~isscalar(numEffects)
		log.error("Cannot create an MVPA dataset: conditions are not modeled all in the same way in the GLM.");
	end
	if numEffects > 1
		log.warn("The MVPA dataset will only contain the first effect for each specified condition.");
	end

	conditionIdx = arrayfun(@(x,y)repmat(x,1,y), labelIndices, cellfun(@(x)size(x,2), columns), UniformOutput=false);
	conditionIdx = [conditionIdx{:}; columns{:}];
	conditionIdx = conditionIdx(:,conditionIdx(3,:) == 1); % Only take the first effect

	labelIndices = conditionIdx(1,:)';
	columns = conditionIdx(2,:)';
	foldIndices = conditionIdx(4,:)';
end

function dat = betasDataset (results, labels, columns)
	dat = ni.dataset.Dataset(ni.types.dimensions.Maps(labels), ...
		results.space, ...
		data.cache(@cacheFcn, [length(columns), results.space.dim]));

	function data = cacheFcn (~)
		data = results.beta(columns,:);
	end
end

function dat = residualsDataset (results)
	residualData = data.cache(@cacheFcn, [results.designMatrix.numRows, results.space.dim]);
	block = [results.designMatrix.block];

	if results.designMatrix.scanSpecificEffects && length(block) > 1
		dat = cell(size(block));
		for i=1:length(block)
			dat{i} = ni.dataset.Dataset(ni.types.dimensions.Series(block(i).numRows), ...
				results.space, residualData{block(i).rowIndex,:});
		end
		dat = [dat{:}];
	else
		dat = ni.dataset.Dataset(ni.types.dimensions.Series(results.designMatrix.numRows), ...
			results.space, residualData);
	end

	function data = cacheFcn (~)
		log.debug("Computing residuals");
		data = extract(results, 1:results.space.dim, "residual");
		log.debug("Residuals computed");
	end
end