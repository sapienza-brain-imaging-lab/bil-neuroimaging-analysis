classdef FmriGlm < ni.glm.Glm
	properties (Access = public, AbortSet, Dependent)
		paradigm(1,1)		ni.glm.fmri.Paradigm
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		protocol(1,:)		ni.glm.fmri.Protocol
	end

	properties (Access = private)
		prParadigm(1,1)		ni.glm.fmri.Paradigm
		prSession(1,:)		ni.reference.dataset.TimeSeries
		prProtocol(1,:)		ni.glm.fmri.Protocol
	end

	methods
		function this = FmriGlm (paradigm, data, options)
			this = this@ni.glm.Glm(ni.glm.fmri.FmriGlmOptions);
			switch nargin
				case 1
					if isa(paradigm, 'ni.glm.fmri.Paradigm')
						this.paradigm = paradigm;
					elseif isa(paradigm, 'ni.reference.dataset.TimeSeries')
						this.data = paradigm;
						this.paradigm = this.data.paradigm();
					else
						this.options = paradigm;
					end
				case 2
					if isa(paradigm, 'ni.glm.fmri.Paradigm')
						this.paradigm = paradigm;
						if isa(data, 'ni.reference.dataset.TimeSeries')
							this.data = data;
						else
							this.options = data;
						end
					else
						this.data = paradigm;
						this.paradigm = this.data.paradigm();
						this.options = data;
					end
				case 3
					this.paradigm = paradigm;
					this.data = data;
					this.options = options;
			end
		end
		
		function paradigm = get.paradigm (this)
			paradigm = this.prParadigm;
		end

		function set.paradigm (this, paradigm)
			if isempty(this.data)
				this.prParadigm = paradigm;
				this.prProtocol(:) = [];
			else
				[this.prParadigm, this.prProtocol] = apply(paradigm, [this.data.protocol]);
			end
			designChanged(this);
		end

		function protocol = get.protocol (this)
			if isempty(this.prProtocol)
				[~, protocol] = apply(this.prParadigm, [this.data.protocol]);
			else
				protocol = this.prProtocol;
			end
		end
	end
	
	methods (Access = protected)		
		function options = checkOptions (this, options)
			arguments
				this(1,1)		ni.glm.Glm %#ok<INUSA>
				options(1,1)	ni.glm.fmri.FmriGlmOptions
			end
		end
		
		function data = getData (this)
			data = this.prSession;
		end

		function setData (this, data)
			arguments
				this(1,1)	ni.glm.fmri.FmriGlm
				data(1,:)	ni.reference.dataset.TimeSeries
			end

			if length(data) > 1
				if ~isscalar(unique([data.repetitionTime]))
					error('ni:data:combine', 'These datasets cannot be combined because they have different repetition times.');
				end
				%if ~sameSpace(getDataset(data))
				%	error('ni:data:combine', 'These datasets cannot be combined because they have different dimensions.');
				%end
			end
			this.prSession = data;
			this.paradigm = apply(this.paradigm, [this.data.protocol]);
			designChanged(this);
		end

		function gSF = computeScaleFactors (this, g)
			% Scale if specified (otherwise session specific grand mean scaling)
			gSF = cell(size(g));
			for i=1:length(g)
				if this.options.globalScaling
					gSF{i} = 100 ./ g{i};
				else
					gSF{i} = repmat(100 ./ mean(g{i}), size(g{i}));
				end
			end
		end

		function results = estimateGlm (this, dataset, data, g, gSF)
			results = estimateGlm@ni.glm.Glm(this, dataset, data, g, gSF);

			% If the paradigm contains seed regions, the GLM has been
			% estimated without them. Now it's time to extract timecourses
			% from seed regions, put them into the protocols, refresh the
			% design matrix and estimate the GLM again
			if ~isempty(this.paradigm.seed)
				data = extract(this.paradigm.seed, results);
				for i=1:length(this.prSession)
					this.prSession(i).protocol.seed = data{i};
				end

				flush(this);
				results = estimateGlm@ni.glm.Glm(this, dataset, data, g, gSF);
			end
		end

		function dataset = denoiseDataset (this, dataset)
			if this.options.icaDenoising == "nonaggressive"
				for i=1:length(dataset)
					[noise, signal] = denoisingComponents(this.paradigm, this.prSession(i), this.options);
					if ~isempty(noise)
						dataset(i) = denoise(dataset(i), 'noise', noise, 'signal', signal);
					end
				end
			end
		end

		function iX0 = getNullColumns (this)
			% As in SPM, all columns are tested, even confounds, apart from
			% the constant of each scan
			column = [this.designMatrix.block.column];
			predictor = [column.predictor];
			isConstant = [predictor.type] == ni.glm.predictor.PredictorType.ConstantTerm;
			iX0 = [column(isConstant).columnIndex];
		end

		function xVi = getAutoCorrelationStructure (this)
			nscan = [this.data.numFrames] - [this.data.startFrames];
			switch this.options.serialCorrelation
				case "AR(1)"
					xVi.Vi		= spm_Ce('ar', nscan, 0.2);
					xVi.form	= 'AR(0.2)';
				case "FAST"
					xVi.Vi		= spm_Ce('fast', nscan, this.prSession(1).repetitionTime);
					xVi.form	= 'FAST';
				otherwise
					xVi.V		= speye(sum(nscan));
					xVi.form	= 'i.i.d';
			end
		end
		
		function K = getFilter (this)
			hpf = this.options.highPassFilter;
			lpf = this.options.lowPassFilter;
			if lpf == 0 && hpf == 0
				K = 1;
				return;
			end

			nscan = [this.data.numFrames] - [this.data.startFrames];
			nsum = [0, cumsum(nscan)];
			rowIndex = arrayfun(@(x,y)(x+1):y, nsum(1:end-1), nsum(2:end), 'UniformOutput', false);

			K = struct( ...
				'row',		rowIndex, ...
				'RT',		{this.prSession.repetitionTime}, ...
				'X0',		[]);
			
			if hpf > 0
				if hpf < 1		% Cut-off given in Hz: convert to period
					hpf = 1 / hpf;
				end
				[K.HParam] = deal(hpf);
				for i=1:length(K)
					K(i).X0 = [K(i).X0, ni.stats.hpf(hpf, nscan(i), this.prSession(i).repetitionTime)];
				end
			end
			
			if lpf > 0
				if lpf < 1		% Cut-off given in Hz: convert to period
					lpf = 1 / lpf;
				end
				[K.LParam] = deal(lpf);
				for i=1:length(K)
					K(i).X0 = [K(i).X0, ni.stats.lpf(lpf, nscan(i), this.prSession(i).repetitionTime)];
				end
			end
		end

		function SPM = glm2spm (this, arg)
			dm = this.designMatrix;
			tr = this.data(1).repetitionTime;

			% Basis functions
			if isempty(this.paradigm.condition)
				bf = ni.glm.bf.CanonicalHRF;
			else
				bf = this.paradigm.condition(1).basisFunction;
			end
			SPM.xBF.dt	= tr / this.options.microtimeResolution;
			SPM.xBF.T	= this.options.microtimeResolution;
			SPM.xBF.T0	= this.options.microtimeOnset;
			switch bf.type
				case ni.glm.bf.BasisFunctionType.CanonicalHRF
					if bf.dispersionDerivative
						SPM.xBF.name = 'hrf (with time and dispersion derivatives)';
					elseif bf.timeDerivative
						SPM.xBF.name = 'hrf (with time derivative)';
					else
						SPM.xBF.name = 'hrf';
					end
				case ni.glm.bf.BasisFunctionType.FourierSet
					SPM.xBF.name = 'Fourier set';
				case ni.glm.bf.BasisFunctionType.HanningFourierSet
					SPM.xBF.name = 'Fourier set (Hanning)';
				case ni.glm.bf.BasisFunctionType.GammaFunctions
					SPM.xBF.name = 'Gamma functions';
				case ni.glm.bf.BasisFunctionType.FiniteImpulseResponse
					SPM.xBF.name = 'Finite Impulse Response';
			end
			switch bf.type
				case ni.glm.bf.BasisFunctionType.CanonicalHRF
				otherwise
					SPM.xBF.length = bf.windowLength;
					SPM.xBF.order = bf.order;
			end
			SPM.xBF.Volterra = 1;
			SPM.xBF.UNITS = 'secs';
			SPM.xBF = spm_get_bf(SPM.xBF);

			% Design
			SPM.xY.RT	= tr;
			SPM.nscan	= [dm.block.numRows];
			SPM.factor	= [];
			for i=1:length(this.data)
				[this.paradigm, prot] = apply(this.paradigm, this.data(i).protocol);
				k = 1;
				for j=1:length(this.paradigm.condition)
					row = prot.trialType == this.paradigm.condition(j).name;
					if ~any(row)
						continue;
					end

					%-Parametric Modulations
					[ex,idx]	= ismember(string([this.paradigm.condition(j).parameter.name]), prot.parameter);
					val			= prot.parameterValue(row, idx(ex));
					ex(ex)		= ~any(isnan(val),1) & any(diff(val,1,1),1);
					param		= this.paradigm.condition(j).parameter(ex);
					parval	    = prot.parameterValue(row, idx(ex));

					%-Time Modulation
					if this.paradigm.condition(j).timeModulation > 0
						p = ni.glm.predictor.ParametricModulation("time");
						p.order = this.paradigm.condition(j).timeModulation;
						param = [p, param]; %#ok<AGROW>
						parval = [prot.onset(row) / 60, parval]; %#ok<AGROW>
					end

					SPM.Sess(i).U(k).name	= {char(this.paradigm.condition(j).name)};
					SPM.Sess(i).U(k).ons	= prot.onset(row);
					SPM.Sess(i).U(k).dur	= prot.duration(row);
					SPM.Sess(i).U(k).orth	= true;
					for p=1:length(param)
						SPM.Sess(i).U(k).P(p).name	= char(param(p).name);
						SPM.Sess(i).U(k).P(p).h		= param(p).order;
						SPM.Sess(i).U(k).P(p).P		= parval(:,p);
					end
					if isempty(param)
						SPM.Sess(i).U(k).P.name = 'none';
						SPM.Sess(i).U(k).P.h	= 0;
					end
					k = k + 1;
				end

				% Add named regressors and denoising (ICA)
				regressor = this.paradigm.regressor;
				if this.options.icaDenoising == "aggressive"
					n = sum(matches(prot.confound.name, regexpPattern("^ica_noise_\d+$")));
					if n > 0
						regressor = [regressor, ni.glm.predictor.RegressorSet("ica_denoising", ...
							'regressorName',"ica_noise_" + (1:n), ...
							'ofInterest',	false)]; %#ok<AGROW>
					end
				end
				R = buildFmriModel(regressor, this.data(i), prot, this.options);
				SPM.Sess(i).C.C		= [R.columnValue];
				SPM.Sess(i).C.name	= cellstr(string([R.columnName]));
				SPM.Sess(i).C.intr	= [R.ofInterest];
			end
			SPM = spm_fMRI_design(SPM, false);

			ofInterest = true(1, size(SPM.xX.X,2));
			for i=1:length(SPM.Sess)
				n = length(SPM.Sess(i).C.intr);
				if n > 0
					ofInterest(SPM.Sess(i).col(end-n+1:end)) = SPM.Sess(i).C.intr;
				end
				SPM.Sess(i).C = rmfield(SPM.Sess(i).C, 'intr');
			end
			if ~all(ofInterest)
				SPM.xX.iC = find(ofInterest);
				SPM.xX.iC(ismember(SPM.xX.iC, SPM.xX.iB)) = [];
				if isempty(SPM.xX.iC)
					SPM.xX.iC = [];
				end
				SPM.xX.iG = find(~ofInterest);
			end

			%-High Pass filter
			SPM.xX.K = getFilter(this);

			%-Autocorrelation
			SPM.xVi = getAutoCorrelationStructure(this);

			%-Map files
			SPM.xY.P = [this.data.file];
			SPM.xY.P = char([SPM.xY.P.fullName]');

			%-Place global variates in xGX
			if this.options.globalScaling
				SPM.xGX.iGXcalc = 'Scaling';
			else
				SPM.xGX.iGXcalc = 'None';
			end
			SPM.xGX.sGXcalc = 'mean voxel value';
			SPM.xGX.sGMsca  = 'session specific';
			SPM.xGX.GM      = 100;

			%-Masking threshold
			if this.options.volumeGlobalThreshold > 0
				gMT = this.options.volumeGlobalThreshold;
			else
				gMT = -Inf;
			end

			%-Place masking structure in xM
			if this.options.maskZeros
				imstr = 'Yes: zero''s treated as missing';
			else
				imstr = 'No';
			end
			SPM.xM = struct(...
				'T',   ones(sum(SPM.nscan), 1),...
				'gMT', gMT,...
				'I',   double(this.options.maskZeros),...
				'VM',  {[]},...
				'xs',  struct( ...
				'Masking',				'analysis threshold', ...
				'Analysis_threshold',	sprintf('images thresholded at %6g times global', gMT), ...
				'Implicit_masking',		imstr, ...
				'Explicit_masking',		'No' ...
				));
			if ~isVolumeGlm(this)
				SPM.xM.T = -Inf;
				SPM.xM.TH = -Inf(sum(SPM.nscan),1);
				SPM.xM.xs.Analysis_threshold = 'None (-Inf)';
			end

			%-Design description - for saving and dsplay
			ntr = cellfun(@length, {SPM.Sess.U});
			SPM.xsDes = struct(...
				'Basis_functions',      SPM.xBF.name,...
				'Number_of_sessions',   sprintf('%d', length(SPM.nscan)),...
				'Trials_per_session',   sprintf('%-3d', ntr),...
				'Interscan_interval',   sprintf('%0.2f {s}',SPM.xY.RT),...
				'High_pass_Filter',     sprintf('[min] Cutoff: %d {s}', this.options.highPassFilter), ...
				'Global_calculation',   SPM.xGX.sGXcalc,...
				'Grand_mean_scaling',   SPM.xGX.sGMsca,...
				'Global_normalisation', SPM.xGX.iGXcalc);

			SPM = configureSpm(this, SPM, arg);
		end
	end

	methods (Access = protected)
		function dm = buildDesignMatrix (this)
			dm = ni.glm.dm.DesignMatrix(ni.glm.dm.Block.empty, this, scanSpecificEffects=this.options.scanSpecificEffects);
			if ~isempty(this.prSession)
				block = model(this.paradigm, this.prSession, this.options);
				dm = addBlock(dm, block);
				dm = setupYscale(dm, 0, this.prSession(1).repetitionTime);
			end
			dm.Yname = "Time (s)";
			dm.contrast = this.paradigm.contrast;
		end
	end
end
