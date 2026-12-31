classdef ExtractedData < matlab.mixin.Copyable
	properties (Access = public, SetObservable, AbortSet, Dependent)
		results(1,1)			ni.results.Results
		region
	end

	properties (Access = public, SetObservable, AbortSet)
		extractionOptions(1,1)	ni.results.ExtractionOptions
		summaryOptions			ni.region.SummaryOptions {mustBeScalarOrEmpty}
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		raw
		weight
		dataset
		adjusted
		nullSpace
		residual
		beta
		resMS
		contrast
		estimate
		eigenimage
	end

	properties (Access = private, Transient)
		prResults				ni.results.Results
		prType					= "index"
		prRegion				= NaN
		prRaw
		prWeight
		prDataset
		prAdjusted
		prNullSpace
		prBeta
		prBaseline
		prPercentBeta
		prEigenImage			= ni.dataset.Dataset.empty
		prResidual
		prResMS
		prContrast
		prEstimate
		prPercent
		prNormalizedBeta
		resultsListener			event.listener
	end

	events (ListenAccess = public, NotifyAccess = private)
		DataUpdated
	end

	methods
		function this = ExtractedData (results, region, arg, earg, sarg)
			arguments
				results(1,1)				ni.results.Results
				region						= []
				arg.extractionOptions(1,1)	ni.results.ExtractionOptions = ni.results.ExtractionOptions
				arg.summaryOptions(1,:)		ni.region.SummaryOptions = ni.region.SummaryOptions.empty
				earg.?ni.results.ExtractionOptions
				sarg.summaryFcn(1,1)		string
				sarg.numComponents(1,1)		double {mustBeInteger, mustBePositive}
			end

			this.prResults = results;
			[this.extractionOptions, soptions] = ni.results.internal.validateExtractionOptions(region, arg, earg, sarg);
			if ~isempty(soptions)
				this.summaryOptions = soptions(1);
			end
			if isobject(region) && length(region) > 1
				this.region = region(1);
				for i=2:numel(region)
					this(i) = copy(this(1)); %#ok<AGROW>
					this(i).region = region(i); %#ok<AGROW>
					if ~isempty(soptions)
						this(i).summaryOptions = soptions(i); %#ok<AGROW>
					end
				end
			else
				this.region = region;
			end
		end

		function results = get.results (this)
			results = this.prResults;
		end

		function set.results (this, results)
			this.prResults = results;
			this.resultsListener = listener(this.prResults, 'ObjectBeingDestroyed', @this.resultsDeleted);
			resetRaw(this);
		end

		function region = get.region (this)
			region = this.prRegion;
		end

		function set.region (this, region)
			if isnumeric(region)
				this.prRegion = ni.region.IndexList(region);
				this.prRegion.name = "ElementList";
			elseif isa(region, 'ni.region.Region')
				assert(isscalar(region), "The 'region' property must be set to a scalar region object.");
				this.prRegion = region;
			else
				region = ni.region.Map(region);
				assert(isscalar(region), "The 'region' property must be set to a scalar region object.");
				this.prRegion = region;
			end
			resetRaw(this);
		end

		function set.extractionOptions (this, options)
			if this.extractionOptions.partialVolumeThreshold ~= options.partialVolumeThreshold ...
					|| this.extractionOptions.applyTargetMask ~= options.applyTargetMask
				resetRaw(this);
			elseif this.extractionOptions.adjustMode ~= options.adjustMode
				resetAdjusted(this);
			elseif ~isequal(this.extractionOptions.adjustContrast, options.adjustContrast) && this.extractionOptions.adjustMode ~= "none"
				resetAdjusted(this);
			elseif this.extractionOptions.percentSignalChange ~= options.percentSignalChange
				resetPercent(this);
			else
				resetNormalization(this);
			end
			this.extractionOptions = options;
		end

		function set.summaryOptions (this, options)
			resetAdjusted(this);
			this.summaryOptions = options;
		end

		function data = get.raw (this)
			extractRaw(this);
			data = this.prRaw;
		end

		function data = get.weight (this)
			applyRegion(this);
			data = this.prWeight;
		end

		function dataset = get.dataset (this)
			if isempty(this.prDataset) && ~isempty(this.prResults)
				name = this.prRegion.name;
				this.prDataset = ni.dataset.Dataset(ni.types.dimensions.Maps(name), ...
					this.prResults.space, this.weight);
			end
			dataset = this.prDataset;
		end

		function signal = get.adjusted (this)
			if this.extractionOptions.percentSignalChange
				computePercent(this);
				signal = this.prPercent;
			else
				extractAdjusted(this);
				signal = this.prAdjusted;
			end
		end

		function X0 = get.nullSpace (this)
			extractAdjusted(this);
			X0 = this.prNullSpace;
		end

		function beta = get.beta (this)
			if this.extractionOptions.noiseNormalization == "none"
				if this.extractionOptions.percentSignalChange
					computePercent(this);
					beta = this.prPercentBeta;
				else
					extractAdjusted(this);
					beta = this.prBeta;
				end
			else
				normalizeBeta(this);
				beta = this.prNormalizedBeta;
			end
		end

		function residual = get.residual (this)
			computeResiduals(this);
			residual = this.prResidual;
		end

		function resMS = get.resMS (this)
			computeResiduals(this);
			resMS = this.prResMS;
		end

		function contrast = get.contrast (this)
			computeContrasts(this);
			contrast = this.prContrast;
		end

		function estimate = get.estimate (this)
			computePredictorEstimates(this);
			estimate = this.prEstimate;
		end

		function eigen = get.eigenimage (this)
			extractAdjusted(this);
			if isnumeric(this.prEigenImage)
				n = size(this.prEigenImage, 2);
				v = zeros(n, this.prResults.space.dim);
				v(:, ~isnan(this.prWeight)) = this.prEigenImage';
				this.prEigenImage = ni.dataset.Dataset(ni.types.dimensions.Maps("eigen" + (1:n)), ...
					this.prResults.space, v);
			end
			eigen = this.prEigenImage;
		end

		function [varargout] = save (this, fileName)
			arguments
				this(1,:)		ni.results.ExtractedData
				fileName(1,1)	string = string(missing)
			end

			if isempty(this)
				return
			end
			if ~isscalar(unique([this.results]))
				error('You cannot save together regional data extracted from different results.');
			end
			rows = this.results(1).dataset.rows;

			parcels = cell(size(this));
			for i=1:length(this)
				n = size(this(i).adjusted, 2);
				if n == 1
					parcels{i} = this(i).region.name;
				else
					parcels{i} = this(i).region.name + string(1:n);
				end
			end
			space = ni.types.dimensions.Parcels(ni.types.structures.Parcel([parcels{:}]));

			D = ni.dataset.Dataset(rows, space, cat(2, this.adjusted));

			if ismissing(fileName)
				varargout = {D};
			else
				if rows.type == ni.types.dimensions.DimensionType.Series
					extension = ".ptseries.nii";
				else
					extension = ".pscalar.nii";
				end
				if ~endsWith(fileName, extension)
					if contains(fileName, '.')
						fileName = extractBefore(fileName, '.');
					end
					fileName = fileName + extension;
				end
				save(D, fileName);
				if nargout
					varargout = {D};
				end
			end
		end
	end

	methods (Access = private)
		function resultsDeleted (this, ~, ~)
			if isvalid(this)
				this.results(:) = [];
			end
		end

		function resetRaw (this)
			this.prRaw = [];
			this.prWeight = [];
			this.prDataset = [];
			resetAdjusted(this);
		end

		function resetAdjusted (this)
			this.prAdjusted = [];
			this.prNullSpace = [];
			this.prBeta = [];
			this.prBaseline = [];
			this.prEigenImage = ni.dataset.Dataset.empty;
			this.prResidual = [];
			this.prResMS = [];
			this.prContrast = [];
			this.prEstimate = [];
			this.prPercent = [];
			this.prNormalizedBeta = [];
			notify(this, 'DataUpdated');
		end

		function resetPercent (this)
			this.prPercent = [];
			this.prPercentBeta = [];
			notify(this, 'DataUpdated');
		end

		function resetNormalization (this)
			this.prNormalizedBeta = [];
			notify(this, 'DataUpdated');
		end

		function applyRegion (this)
			if isempty(this.prWeight)
				this.prWeight = apply(this.prRegion, this.prResults.space, ...
					'partialVolumeThreshold', this.extractionOptions.partialVolumeThreshold, ...
					'applyTargetMask', this.extractionOptions.applyTargetMask, ...
					'returnDataset', false);
			end
		end

		function extractRaw (this)
			if isempty(this.prRaw)
				applyRegion(this);
				this.prRaw	= this.prResults.dataset.data(:, ~isnan(this.prWeight));
			end
		end

		function extractAdjusted (this)
			if isempty(this.prAdjusted)
				extractRaw(this);
				if (this.extractionOptions.adjustMode == "none")
					adjustContrast = ni.glm.contrast.Contrast.empty;
				elseif isempty(this.extractionOptions.adjustContrast)
					adjustContrast = effectsOfInterest(this.results.designMatrix);
				else
					adjustContrast = this.extractionOptions.adjustContrast;
				end
				if isempty(this.summaryOptions)
					[this.prAdjusted, this.prBeta, this.prNullSpace] = adjustData(this.prResults, this.prRaw, adjustContrast);
				elseif this.extractionOptions.adjustMode == "beforeSummary"
					weights = this.prWeight(~isnan(this.prWeight));
					[adjData, beta, this.prNullSpace] = adjustData(this.prResults, this.prRaw, adjustContrast);
					[this.prAdjusted, this.prEigenImage] = summarize(this.summaryOptions, adjData, weights);
					this.prBeta = computeBeta(this.prResults, this.prAdjusted);

					% The mean signal has been removed from the adjusted data
					options = this.summaryOptions;
					if options.summaryFcn == "eigen"
						options = ni.region.SummaryOptions(summaryFcn="mean");
					end
					this.prBaseline = summarize(options, beta, weights);
				else
					[adjData, this.prEigenImage] = summarize(this.summaryOptions, this.prRaw, this.prWeight(~isnan(this.prWeight)));
					[this.prAdjusted, this.prBeta, this.prNullSpace] = adjustData(this.prResults, adjData, adjustContrast);
				end
				if isempty(this.prBaseline)
					this.prBaseline = this.prBeta;
				end
			end
		end

		function computePercent (this)
			% Convert data into percent signal change
			if this.extractionOptions.percentSignalChange && isempty(this.prPercent)
				extractAdjusted(this);
				[this.prPercent, this.prPercentBeta] = percentSignalChange(this.prResults, this.prAdjusted, this.prBaseline);
			end
		end

		function computeResiduals (this)
			if isempty(this.prResidual)
				extractAdjusted(this);
				[this.prResidual, this.prResMS] = computeResiduals(this.prResults, this.prAdjusted);
			end
		end

		function computeContrasts (this)
			if isempty(this.prContrast)
				computeResiduals(this);
				this.prContrast = computeContrasts(this.prResults, this.prBeta, this.prResMS, this.prResidual);
			end
		end

		function computePredictorEstimates (this)
			if isempty(this.prEstimate)
				computeResiduals(this);
				this.prEstimate = estimatePredictors(this.prResults, this.prBeta, this.prResMS);
			end
		end

		function normalizeBeta (this)
			if this.extractionOptions.noiseNormalization ~= "none" ...
					&& isempty(this.prNormalizedBeta)
				computeResiduals(this);
				this.prNormalizedBeta = normalizePattern(this.prResults, this.prBeta, this.prResidual, this.extractionOptions.noiseNormalization);
			end
		end
	end
end
