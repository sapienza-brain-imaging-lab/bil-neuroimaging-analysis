function D = rdm (this, patterns, options, arg)
	arguments (Input)
		this(1,1)		ni.mvpa.MvpaDataset
		patterns(1,1)	ni.mvpa.Patterns
		options(1,1)	ni.mvpa.RdmOptions = ni.mvpa.RdmOptions
		arg.?ni.mvpa.RdmOptions
	end

	arguments (Output)
		D(1,1)			ni.dataset.Dataset
	end

	fn = fieldnames(arg);
	for i=1:length(fn)
		options.(fn{i}) = arg.(fn{i});
	end

	if this.numElements ~= patterns.numElements
		log.error('Number of elements in MVPA dataset and pattern space must match.');
	end

	if any(options.distance == ["mahalanobis", "crossnobis"]) && isempty(this.residuals)
		log.warn("Cannot calculate %s distances because of missing residuals: switching to euclidean distances.", options.distance);
		options.distance = "euclidean";
	end
	if options.distance == "crossnobis" && this.numFolds == 1
		log.warn("Crossnobis distances cannot be calculated because there is only one fold: switching to mahalanobis distances.");
		options.distance = "mahalanobis";
	end

	log.debug("Computing a %s RDM with %s distance: %d labels, %d folds, %d elements, %d patterns", patterns.type, options.distance, this.numLabels, this.numFolds, patterns.numElements, patterns.numPatterns);
	triIdx = logical(tril(ones(length(this.labels)), -1));
	d = compute_rdm(this, patterns, options, triIdx);

	rows = ni.types.dimensions.Series(sum(triIdx(:)));
	rows.unit = ni.types.dimensions.SeriesUnit.Unknown;
	spec = ni.mvpa.RdmSpec;
	spec.numObservations = this.numObservations;
	spec.numLabels = this.numLabels;
	spec.numFolds = this.numFolds;
	spec.numPatterns = patterns.numPatterns;
	spec.patternType = patterns.type;
	spec.labels = this.labels;
	spec.distance = options.distance;
	spec.removeMean = options.removeMean;

	D = ni.dataset.Dataset(rows, patterns.destSpace, d);
	D = ni.mvpa.RdmDataset(D, spec);
end

function d = compute_rdm (this, patterns, options, triIdx)
	d = zeros(this.numLabels*(this.numLabels-1)/2, patterns.numPatterns);

	switch options.distance
		case "euclidean"
			data = averagePatterns(this, byFold=false);
			for i=1:patterns.numPatterns
				rdm = calc_rdm_euclidean(data(:, patterns.mask(i,:)), [], options.removeMean);
				d(:,i) = rdm(triIdx);
			end
		case "correlation"
			data = averagePatterns(this, byFold=false);
			for i=1:patterns.numPatterns
				rdm = calc_rdm_correlation(data(:, patterns.mask(i,:)));
				d(:,i) = rdm(triIdx);
			end
		case "mahalanobis"
			data = averagePatterns(this, byFold=false);
			if iscell(this.residuals)
				residuals = cat(1, this.residuals{:});
			else
				residuals = this.residuals;
			end
			for i=1:patterns.numPatterns
				precision = inv(ni.stats.estimateCovariance(residuals(:, patterns.mask(i,:)), df=sum(this.df)));
				rdm = calc_rdm_euclidean(data(:, patterns.mask(i,:)), precision, options.removeMean);
				d(:,i) = rdm(triIdx);
			end
		case "crossnobis"
			data = averagePatterns(this, byFold=true);
			if iscell(this.residuals)
				for i=1:patterns.numPatterns
					noise = cellfun(@(r,df)ni.stats.estimateCovariance(r(:, patterns.mask(i,:)), df=df), this.residuals, num2cell(this.df), UniformOutput=false);
					d(:,i) = calc_rdm_crossnobis(data(:, patterns.mask(i,:), :), this.numLabels, this.numFolds, noise, options.removeMean, triIdx);
				end
			else
				for i=1:patterns.numPatterns
					noise = ni.stats.estimateCovariance(this.residuals(:, patterns.mask(i,:)), df=this.df);
					d(:,i) = calc_rdm_crossnobis(data(:, patterns.mask(i,:), :), this.numLabels, this.numFolds, noise, options.removeMean, triIdx);
				end
			end
	end
end

function rdm = calc_rdm_euclidean (data, precision, removeMean)
	% Calculates an RDM from a dataset using Euclidean/Mahalanobis distance
	%
	% Mahalanobis rdm = ||x_i||_precision^2 + ||x_j||_precision^2 - 2*<x_i, x_j>_precision
	%
	% If precision is not specified, we assume the identity matrix, and
	% the forumula reduces to Euclidean distance:
	%
	% Euclidean rdm = ||x_i||^2 + ||x_j||^2 - 2*x_i*x_j

	if removeMean
		data = data - mean(data, 2);
	end

	% Calculate kernel: measurements * noise * measurements'
	if isempty(precision)
		kernel = data * data';
	else
		kernel = data * precision * data';
	end

	% Calculate RDM:
	diag_kernel = diag(kernel);
	rdm = diag_kernel + diag_kernel' - 2 * kernel;
end

function rdm = calc_rdm_correlation (data)
	% Calculates an RDM from a dataset using correlation distance

	% Normalize each row to unit norm
	data = data - mean(data, 2);
	data = data ./ sqrt(sum(data.^2, 2));

	% Calculate correlation distance
	rdm = 1 - (data * data');
end

function d = calc_rdm_crossnobis (data, nlabels, nfolds, covariance, removeMean, triIdx)
	if removeMean
		data = data - mean(data, 2);
	end
	if ~iscell(covariance)
		precision = inv(covariance);
	end

	% Calculate RDM for each pair of folds
	n = nfolds * (nfolds-1) / 2;
	d = zeros(nlabels * (nlabels-1) / 2, 1);
	for i = 1:(nfolds-1)
		for j = (i + 1):nfolds
			if iscell(covariance)
				precision = inv((covariance{i} + covariance{j}) / 2);
			end

			% Calculate RDM for a single fold pair
			kernel = data(:,:,i) * precision * data(:,:,j)';
			diag_kernel = diag(kernel);
			rdm = diag_kernel + diag_kernel' - kernel - kernel';
			d = d + rdm(triIdx);
		end
	end
	d = d ./ n;
end
