classdef Condition < ni.glm.predictor.Predictor
	properties (Access = public, Dependent)
		basisFunction
		parameter(1,:)
	end
	
	properties (Access = public)
		timeModulation(1,1)				double {mustBeInteger, mustBeNonnegative} = 0
		orthogonalizeParameters(1,1)	logical = true
	end
	
	properties (Access = private)
		prBasisFunction					= ni.glm.bf.CanonicalHRF
		prParameter						= ni.glm.predictor.ParametricModulation.empty
	end
	
	methods
		function this = Condition (varargin)
			if ~nargin
				varargin = {'condition'};
			end
			this = this@ni.glm.predictor.Predictor(ni.glm.predictor.PredictorType.Condition, varargin{:});
			for i=1:length(this)
				this(i) = configure(this(i));
			end
		end
		
		function basisFunction = get.basisFunction (this)
			basisFunction = this.prBasisFunction;
		end
		
		function parameter = get.parameter (this)
			parameter = this.prParameter;
		end
		
		function this = set.basisFunction (this, basisFunction)
			basisFunction = ni.glm.bf.BasisFunction.create(basisFunction);
			if ~isscalar(basisFunction)
				error('ni:glm:basisfunction', 'Basis function must be a scalar object.');
			end
			this.prBasisFunction = basisFunction;
			this = configure(this);
		end
		
		function this = set.parameter (this, parameter)
			this.prParameter = ni.glm.predictor.ParametricModulation(parameter, this.ofInterest);
			this = configure(this);
		end
	end
	
	methods
		function modulation = modulations (this)
			% Modulations of this condition, including time, with their names
			% in the design matrix, e.g. "faceByLoad"
			modulation = this.prParameter;
			if this.timeModulation > 0
				time = ni.glm.predictor.ParametricModulation("time", this.ofInterest);
				time.order = this.timeModulation;
				modulation = [configure(time, this.columnName), modulation];
			end
			name = string([modulation.name]);
			modulation = copy(modulation, this.name + "By" + upper(extractBefore(name, 2)) + extractAfter(name, 1));
		end
	end

	methods (Access = private)
		function this = configure (this)
			this.columnName = columnSuffix(this.prBasisFunction);
			for i=1:length(this.prParameter)
				this.prParameter(i) = configure(this.prParameter(i), this.columnName);
				%this.prParameter(i).ofInterest 
			end
		end
	end
	
	methods (Access = protected)
		function column = getFmriModel (condition, data, prot, options)
			k	= data.numFrames - data.startFrames;
			bf	= get(condition.basisFunction, data.repetitionTime, options.microtimeResolution);
			T	= options.microtimeResolution;
			T0	= options.microtimeOnset;
			dt	= data.repetitionTime / options.microtimeResolution;
			
			column = ni.glm.dm.ColumnSet.empty;
			row	 = prot.trialType == condition.name;
			if ~any(row)
				return;
			end
			ons	 = prot.onset(row);
			dur	 = prot.duration(row);
			if any(isnan([ons; dur]))
				error('ni:condition:nan', 'Missing onset or duration in trials of type "%s".', condition.name);
			end

			%-Peri-stimulus times {seconds}
			pst = (0:(k-1))*T*dt - min(ons);
			for j = 1:length(ons)
				w      = (0:(k-1))*T*dt - ons(j);
				v      = find(w >= 0);
				pst(v) = w(v);
			end
			
			%-Parametric Modulations
			[ex,idx]	= ismember(string([condition.parameter.name]), prot.parameter);
			val			= prot.parameterValue(row, idx(ex));
			ex(ex)		= ~any(isnan(val),1) & any(diff(val,1,1),1);
			param		= modulations(condition);
			param(find(~ex) + (condition.timeModulation > 0)) = [];
			parval	    = prot.parameterValue(row, idx(ex));
			
			%-Time Modulation
			if condition.timeModulation > 0
				parval = [ons / 60, parval];
			end
			condition.parameter(:) = [];
			predictor = [condition, param];
			
			%-Interaction with causes (u) - 1st = main effects
			u = ons .^ 0;
			center = false;
			for q = 1:length(param)
				u = [u, parval(:,q) .^ (1:param(q).order)]; %#ok<AGROW>
				center = [center, repmat(param(q).meanCentering, 1, param(q).order)]; %#ok<AGROW>
			end

			%-Orthogonalise inputs
			if condition.orthogonalizeParameters
				% When this option is true, we orthogonalize parameters
				% relative to the unmodulated condition regressor AND to
				% each other, in the order they are entered.
				% Orthogonalization also implies mean centering
				u = spm_orth(u);
			else
				% When orthogonalization is disabled, each parameter may be
				% mean centered or not, depending on the specific option
				u(:,center) = u(:,center) - mean(u(:,center), 1);
			end
			
			%-And scale so sum(u*dt) = number of events, if event-related
			if ~any(dur)
				u = u/dt;
			end
			
			%-Create stimulus functions (32 bin offset)
			ton = round(ons/dt) + 33;               % onsets
			tof = round(dur/dt) + ton + 1;          % offset
			sf	= zeros(k*T + 128, size(u,2));
			ton = max(ton,1);
			tof = max(tof,1);
			for j = 1:length(ton)
				if size(sf,1) > ton(j)
					sf(ton(j),:) = sf(ton(j),:) + u(j,:);
				end
				if size(sf,1) > tof(j)
					sf(tof(j),:) = sf(tof(j),:) - u(j,:);
				end
			end
			sf = cumsum(sf);                         % integrate
			u  = sf(1:(k*T + 32),:);                 % stimulus
			
			%-Convolve stimulus functions with basis functions
			rows  = (0:(data.numFrames - data.startFrames - 1))*T + T0 + 32;
			numBf = size(bf,2);
			Xall = cell(1, size(u,2));
			for k = 1:size(u,2)
				X = [];
				for p = 1:numBf
					x = u(:,k);
					d = 1:length(x);
					x = conv(full(x), bf(:,p));
					x = x(d);
					X = [X x]; %#ok<AGROW>
				end
				
				%-Resample regressors at acquisition times (32 bin offset)
				Xall{k} = X(rows,:);

				%-Orthogonalise (within trial type)
				if condition.orthogonalizeParameters
					% When this option is true, we orthogonalize parameters
					% relative to the unmodulated condition regressor AND to
					% each other, in the order they are entered.
					Xall{k} = orthogonalizeColumns(Xall, k, 1:k-1);
				else
					% When this option is false, each parameter is
					% orthogonalized only relative to the unmodulated
					% condition regressor.
					Xall{k} = orthogonalizeColumns(Xall, k, 1);
				end
			end

			%-One set of columns per predictor, with all its powers
			last = cumsum([1, param.order]);
			first = [1, last(1:end-1) + 1];
			for k = 1:length(predictor)
				j = first(k):last(k);
				column(k) = ni.glm.dm.ColumnSet(predictor(k), [Xall{j}], u(:,j));
			end
		end
	end
end


function X = orthogonalizeColumns (data, target, source)
	source(source == target) = [];
	source = [data{source}];
	target = [data{target}];
	X = spm_orth([source, target]);
	X(:,1:size(source,2)) = [];
end