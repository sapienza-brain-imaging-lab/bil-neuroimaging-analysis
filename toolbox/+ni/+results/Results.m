classdef Results < ni.results.internal.ResultsIo
	properties (Access = public, Dependent, SetObservable)
		contrast(1,:)	ni.glm.contrast.BaseContrast
	end

	properties (Access = public)
		% Function testing contrasts on regional data, if saved maps do not
		% come from this GLM: [amplitude, stat] = fcn(results, data, amplitude, stat),
		% with images in the rows of data, and contrasts in the rows of the others
		regionalContrastFcn		function_handle {mustBeScalarOrEmpty}
	end

	properties (Access = private, Transient)
		prContrast		= ni.results.contrast.Contrast.empty
		prDummyContrast = ni.results.contrast.Contrast.empty
		listeners		event.listener
		dummyListeners	event.listener
	end

	methods (Access = {?ni.glm.Glm, ?ni.spm12.results})
		function this = Results (varargin)
			this = this@ni.results.internal.ResultsIo(varargin{:});
		end
	end

	methods
		function contrast = get.contrast (this)
			if isempty(this.prContrast)
				createContrasts(this);
			end
			contrast = [getDummyContrasts(this), this.prContrast];
		end

		function set.contrast (this, contrast)
			% Check and filter contrasts
			name = string([contrast.name]);
			if length(unique(name)) < length(name)
				error('Duplicate contrast name.');
			end
			D = getDummyContrasts(this);
			contrast(ismember(name, string([D.name]))) = [];

			% Put contrasts into design matrix
			dm = this.designMatrix;
			dm.contrast = contrast;
			this.designMatrix = dm;

			% Create contrasts
			createContrasts(this);
		end

		function C = findContrast (this, cname)
			arguments
				this(1,1)	ni.results.Results
				cname(1,:)	string
			end

			[ex,j] = ismember(cname, string([this.contrast.name]));
			if ~all(ex)
				error('Contrast %s does not exist.', cname(find(~ex,1)));
			end
			C = this.contrast(j);
		end

		function C = getContrast (this, varargin)
			% Contrasts on predictors with more than one column are F contrasts:
			% the T contrasts of each column are added to the results, but not
			% returned
			if nargin == 2 && isa(varargin{1}, 'ni.glm.contrast.BaseContrast')
				D = varargin{1};
			elseif nargin == 2
				[ex,j] = ismember(varargin{1}, string([this.contrast.name]));
				if all(ex)
					C = this.contrast(j);
					return;
				else
					D = ni.glm.contrast.define(varargin{:});
				end
			else
				D = ni.glm.contrast.define(varargin{:});
			end
			C = apply(D, this);
			ex = ismember(string([C.name]), string([this.contrast.name]));
			if ~all(ex)
				this.contrast = [this.prContrast, C(~ex)];
			end
			C = C(ismember(string([C.name]), string([D.name])));
		end

		function [varargout] = extract (this, input, what, arg, earg, sarg)
			arguments
				this(1,1)		ni.results.Results
				input
			end

			arguments (Repeating)
				what(1,1)		string {mustBeMember(what, ["raw","adjusted","residual","beta","resMS","contrast","estimate","eigenimage"])}
			end

			arguments
				arg.extractionOptions(1,1)	ni.results.ExtractionOptions = ni.results.ExtractionOptions
				arg.summaryOptions(1,:)		ni.region.SummaryOptions = ni.region.SummaryOptions.empty
				earg.?ni.results.ExtractionOptions
				sarg.summaryFcn(1,1)		string
				sarg.numComponents(1,1)		double {mustBeInteger, mustBePositive}
			end

			[eoptions, soptions] = ni.results.internal.validateExtractionOptions(input, arg, earg, sarg);
			edata = ni.results.ExtractedData(this, input, ...
				'extractionOptions', eoptions, ...
				'summaryOptions', soptions);
			if isempty(what)
				varargout = {edata};
			else
				n = min(nargout, length(what));
				varargout = cell(1, n);
				if isscalar(edata)
					for i=1:n
						varargout{i} = edata.(what{i});
					end
				else
					for i=1:n
						varargout{i} = {edata.(what{i})};
					end
				end
			end
		end

		function [data, beta, nullSpace] = adjust (this, data, arg)
			arguments
				this(1,1)						ni.results.Results
				data(:,:)						double {mustBeReal}
				arg.percentSignalChange(1,1)	logical = false
				arg.adjustContrast				{mustBeA(arg.adjustContrast, ["char","string","ni.glm.contrast.Contrast"])}
				arg.noiseNormalization(1,1)		string {mustBeMember(arg.noiseNormalization,["none","univariate","multivariate"])} = "none"
			end

			% Validate contrast for null-space adjustment
			if isfield(arg, 'adjustContrast')
				if ischar(arg.adjustContrast)
					arg.adjustContrast = string(arg.adjustContrast);
				end
				mustBeScalarOrEmpty(arg.adjustContrast);
				if isempty(arg.adjustContrast)
					arg.adjustContrast = ni.results.contrast.Contrast.empty;
				else
					if isstring(arg.adjustContrast)
						arg.adjustContrast = ni.glm.contrast.define(arg.adjustContrast);
					else
						mustBeA(arg.adjustContrast, "ni.glm.contrast.Contrast");
					end
					if arg.adjustContrast.type ~= ni.glm.contrast.ContrastType.F
						error('The contrast to adjust data for must be an F contrast.');
					end
				end
			else
				arg.adjustContrast = effectsOfInterest(this.designMatrix);
			end

			% Filter and adjust data
			assert(size(data,1) == this.designMatrix.numRows, 'Invalid number of data points.');
			[data, beta, nullSpace] = adjustData(this, data, arg.adjustContrast);

			% Percent signal change
			if arg.percentSignalChange
				[data, beta] = percentSignalChange(this, data, beta);
			end

			% Noise normalization
			if arg.noiseNormalization ~= "none"
				residual = computeResiduals(this, data);
				beta = normalizePattern(this, beta, residual, arg.noiseNormalization);
			end
		end
	end

	methods (Access = ?ni.results.ExtractedData)
		function [data, beta, X0] = adjustData (this, data, contrast)
			% Filter and adjust data
			if isfield(this.xX, 'K')
				K = this.xX.K;
			else
				K = getGlmFilter(this.glm);
			end
			data = spm_filter(K, full(this.xX.W) * data);	% Whiten and filter
			beta = this.xX.pKX * data;						% Parameter estimates
			if ~isempty(contrast)							% Remove null space of contrast
				contrast = apply(contrast, this);
				data = data - spm_FcUtil('Y0', contrast.xCon, this.xX.xKXs, beta);
				X0 = spm_FcUtil('X0', contrast.xCon, this.xX.xKXs);
			else
				X0 = this.xX.xKXs.X(:,~this.designMatrix.ofInterest);
			end
			if isfield(this.xX, 'K') && isfield(this.xX.K, 'X0')
				X0 = [X0, blkdiag(this.xX.K.X0)];
			end
			X0 = X0(:,any(X0));
		end

		function beta = computeBeta (this, data)
			beta	= this.xX.pKX * data;
		end

		function [data, beta] = percentSignalChange (this, data, baseline)
			% Convert data into percent signal change. BASELINE has the
			% estimates of the constant terms before adjusting the data
			column		= [this.designMatrix.block.column];
			predictor	= [column.predictor];
			column		= column([predictor.type] == ni.glm.predictor.PredictorType.ConstantTerm);
			for i=1:length(column)
				rows = column(i).rowIndex;
				data(rows,:) = data(rows,:) ./ baseline(column(i).columnIndex,:) .* 100;
			end
			beta = this.xX.pKX * data;
		end

		function [Yr, resMS] = computeResiduals (this, data)
			Yr = spm_sp('r', this.xX.xKXs, data);
			resMS = sum(Yr.^2) ./ this.xX.trRV;
		end

		function C = computeContrasts (this, beta, resMS, residual)
			C = ni.results.contrast.ContrastResults(this, beta, resMS, residual);
		end

		function beta = normalizePattern (this, beta, Yr, noiseNormalization)
			% Normalize pattern data
			if noiseNormalization ~= "none"
				for i=1:length(this.designMatrix.block)
					rows = this.designMatrix.block(i).rowIndex;
					cols = this.designMatrix.block(i).columnIndex(this.designMatrix.block(i).ofInterest);
					switch noiseNormalization
						case "univariate"
							sigma = Yr(rows,:)' * Yr(rows,:) ./ length(rows);
							beta(cols,:) = beta(cols,:) ./ sqrt(diag(sigma))';
						case "multivariate"
							beta(cols,:) = beta(cols,:) / sqrtm(ni.stats.covariance(Yr(rows,:)));
					end
				end
			end
		end

		function estimate = estimatePredictors (this, beta, resMS)
			C = effectsOfInterest(this.designMatrix);
			Predictor = C.predictor';
			Beta = C.coefficient * beta;
			SE   = sqrt(diag(C.coefficient * this.xX.Bcov * C.coefficient') .* resMS);
			estimate = table(Predictor, Beta, SE);
		end
	end

	methods (Access = private)
		function createContrasts (this)
			% Filter contrasts
			C = this.designMatrix.contrast;
			D = getDummyContrasts(this);
			C(ismember(string([C.name]), string([D.name]))) = [];

			% Compare to existing contrasts and set
			[ex,j] = ismember(C, this.prContrast);
			C(ex) = this.prContrast(j(ex));
			C(~ex) = apply(C(~ex), this);
			this.prContrast = C;
			this.listeners = event.listener(this.prContrast, 'ObjectBeingDestroyed', @this.contrastDeleted);
		end

		function C = getDummyContrasts (this)
			% Define dummy contrasts
			if isempty(this.prDummyContrast)
				C = [effectsOfInterest(this.designMatrix), dummyContrasts(this.designMatrix)];
				this.prDummyContrast = apply(C, this);
				this.dummyListeners = event.listener(this.prDummyContrast, 'ObjectBeingDestroyed', @this.dummyContrastDeleted);
			end
			C = this.prDummyContrast;
		end

		function contrastDeleted (this, contrast, ~)
			if isvalid(this)
				this.prContrast(this.prContrast == contrast) = [];
			end
		end

		function dummyContrastDeleted (this, contrast, ~)
			if isvalid(this)
				this.prDummyContrast(this.prDummyContrast == contrast) = [];
			end
		end
	end
end
