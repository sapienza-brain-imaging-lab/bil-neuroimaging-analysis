classdef Seed < ni.glm.predictor.Predictor
	properties (Access = public, Dependent)
		region
	end

	properties (Access = public)
		extractionOptions(1,1)	ni.results.ExtractionOptions
		summaryOptions(1,1)		ni.region.SummaryOptions
	end

	properties (Access = private, Transient)
		prRegion(1,1)			ni.region.Region = ni.region.IndexList([])
	end

	methods
		function this = Seed (varargin)
			if ~nargin
				varargin = {'seed'};
			end
			this = this@ni.glm.predictor.Predictor(ni.glm.predictor.PredictorType.Seed, varargin{:});
		end

		function region = get.region (this)
			region = this.prRegion;
		end

		function this = set.region (this, region)
			if isnumeric(region)
				this.prRegion = ni.region.IndexList(region);
			elseif isa(region, 'ni.region.Region')
				assert(isscalar(region), "The 'region' property must be set to a scalar region object.");
				this.prRegion = region;
			elseif isstruct(region) && isscalar(region)
				this.prRegion = decodeJson(ni.region.Region, jsonencode(region));
			else
				region = ni.region.Map(region);
				assert(isscalar(region), "The 'region' property must be set to a scalar region object.");
				this.prRegion = region;
			end
			this.prRegion.name = this.name;
		end

		function data = extract (this, results)
			arguments
				this(1,:)		ni.glm.predictor.Seed
				results(1,1)	ni.results.Results
			end

			block = results.designMatrix.block;
			data = repmat({table}, 1, length(block));
			if isempty(this)
				return;
			end

			values = cell(size(this));
			for i=1:length(this)
				values{i} = extract(results, this.prRegion(i), "adjusted", extractionOptions=this(i).prExtractionOptions, summaryOptions=this(i).prSummaryOptions);
				values{i} = values{i}(:,1);
			end
			values = cat(2, values{:});

			for i=1:length(block)
				data{i} = array2table(values(block(i).rowIndex,:), VariableNames=[this.name]);
			end
		end
	end

	methods (Static)
		function this = define (s)
			arguments
				s(1,1)	struct
			end

			this = ni.glm.predictor.Seed.empty;
			fn = fieldnames(s);
			for i=1:length(fn)
				this(i) = ni.glm.predictor.Seed(fn{i});
				this(i).region = s.(fn{i});
			end
		end
	end

	methods (Access = protected)
		function column = getFmriModel (this, ~, prot, ~)
			column = ni.glm.dm.ColumnSet.empty;
			if any(this.name == prot.seed.name)
				value = prot.seed.table.(this.name);
				if ~any(isnan(value),1) && any(diff(value,1,1))
					value = value - mean(value,1);
					column = ni.glm.dm.ColumnSet(this, value);
				end
			end
		end
	end
end