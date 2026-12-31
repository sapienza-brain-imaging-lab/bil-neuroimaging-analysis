classdef Paradigm
	properties (Access = public, Dependent)
		% Independent variables (predictors)
		condition(1,:)
		regressor(1,:)
		seed(1,:)
		interaction(1,:)
		contrast(1,:)	ni.glm.contrast.BaseContrast
	end

	properties (Access = public)
		options(1,1)	ni.glm.fmri.ParadigmOptions
	end

	properties (Access = private)
		prCondition		= ni.glm.predictor.Condition.empty(1,0)
		prRegressor		= ni.glm.predictor.RegressorSet.empty(1,0)
		prSeed			= ni.glm.predictor.Seed.empty(1,0)
		prInteraction	= ni.glm.predictor.Interaction.empty(1,0)
		prContrast		= ni.glm.contrast.Contrast.empty(1,0)
	end

	methods
		function this = Paradigm (protocol, options, arg)
			arguments
				protocol(1,:)	ni.glm.fmri.Protocol = ni.glm.fmri.Protocol.empty
				options			ni.glm.fmri.ParadigmOptions {mustBeScalarOrEmpty} = ni.glm.fmri.ParadigmOptions.empty
				arg.?ni.glm.fmri.ParadigmOptions
			end

			arg = namedargs2cell(arg);
			this.options = ni.glm.fmri.ParadigmOptions(options, arg{:});
			if ~isempty(protocol)
				this = apply(this, protocol);
			end
		end

		function condition = get.condition (this)
			condition = this.prCondition;
		end

		function regressor = get.regressor (this)
			regressor = this.prRegressor;
		end

		function seed = get.seed (this)
			seed = this.prSeed;
		end

		function interaction = get.interaction (this)
			interaction = this.prInteraction;
		end

		function contrast = get.contrast (this)
			contrast = this.prContrast;
		end

		function this = set.condition (this, condition)
			condition = ni.glm.predictor.Condition(condition);
			if ~isempty(condition)
				if length(unique([condition.name])) < length(condition)
					error('ni:paradigm:duplicate', 'Duplicate condition name.');
				end
				predictor = [this.prRegressor, this.prSeed, this.prInteraction];
				if any(ismember([condition.name], string([predictor.name])))
					error('ni:paradigm:duplicate', 'Duplicate predictor name.');
				end
			end
			this.prCondition = condition;
			this = checkInteractions(this);
			this = checkContrasts(this);
		end

		function this = set.regressor (this, regressor)
			regressor = ni.glm.predictor.RegressorSet(regressor);
			if ~isempty(regressor)
				if length(unique([regressor.name])) < length(regressor)
					error('ni:paradigm:duplicate', 'Duplicate regressor name.');
				end
				predictor = [this.prCondition, this.prSeed, this.prInteraction];
				if any(ismember([regressor.name], string([predictor.name])))
					error('ni:paradigm:duplicate', 'Duplicate predictor name.');
				end
			end
			this.prRegressor = regressor;
			this = checkInteractions(this);
			this = checkContrasts(this);
		end

		function this = set.seed (this, seed)
			seed = ni.glm.predictor.Seed(seed);
			if ~isempty(seed)
				if length(unique([seed.name])) < length(seed)
					error('ni:paradigm:duplicate', 'Duplicate seed name.');
				end
				predictor = [this.prCondition, this.prRegressor, this.prInteraction];
				if any(ismember([seed.name], string([predictor.name])))
					error('ni:paradigm:duplicate', 'Duplicate predictor name.');
				end
			end
			this.prSeed = seed;
			this = checkInteractions(this);
			this = checkContrasts(this);
		end

		function this = set.interaction (this, interaction)
			interaction = ni.glm.predictor.Interaction(interaction);
			if ~isempty(interaction)
				if length(unique([interaction.name])) < length(interaction)
					error('ni:paradigm:duplicate', 'Duplicate interaction name.');
				end
				predictor = [this.prCondition, this.prRegressor, this.prSeed];
				if any(ismember([interaction.name], string([predictor.name])))
					error('ni:paradigm:duplicate', 'Duplicate predictor name.');
				end
				seeds = string([this.prSeed.name]);
				predictors = string([predictor.name]);
				for i=1:length(interaction)
					hasSeed = false;
					for j=1:length(interaction(i).predictor)
						if any(interaction(i).predictor(j) == seeds)
							hasSeed = true;
						elseif ~any(interaction(i).predictor(j) == predictors)
							error('ni:paradigm:interaction', 'Invalid predictor name in interaction %s.', interaction(i).name);
						end
					end
					if ~hasSeed
						error('ni:paradigm:interaction', 'No seed specified in interaction %s.', interaction(i).name);
					end
				end
			end
			this.prInteraction = interaction;
			this = checkContrasts(this);
		end

		function this = set.contrast (this, contrast)
			if ~isempty(contrast) && length(unique([contrast.name])) < length(contrast)
				error('ni:paradigm:duplicate', 'Duplicate contrast name.');
			end
			this.prContrast = contrast;
			this = checkContrasts(this);
		end

		function this = addContrast (this, varargin)
			if nargin == 2 && isa(varargin{1}, 'ni.glm.contrast.Contrast')
				C = varargin{1};
			else
				C = ni.glm.contrast.define(varargin{:});
			end
			this.contrast = [this.contrast, C(:)'];
		end

		function [this, prot] = apply (this, prot)
			arguments
				this(1,1)		ni.glm.fmri.Paradigm
				prot(1,:)		ni.glm.fmri.Protocol
			end

			% Change trial type column
			if ~isempty(prot) && ~isempty(this.options.trialTypeColumn)
				[prot.trialTypeColumn] = deal(this.options.trialTypeColumn);
			end

			% Customize protocol
			if ~isempty(this.options.customizeProtocol)
				for i=1:length(prot)
					prot(i) = feval(this.options.customizeProtocol, prot(i));
				end
			end

			this = conditionsFromProtocol(this, prot);
			this = regressorsFromProtocol(this, prot);
		end

		function block = model (this, data, options)
			arguments
				this(1,1)		ni.glm.fmri.Paradigm
				data(1,:)		ni.reference.dataset.TimeSeries
				options(1,1)	ni.glm.fmri.FmriGlmOptions
			end

			[this, protocol] = apply(this, [data.protocol]);
			if options.icaDenoising == "aggressive"
				ica = denoisingRegressors(protocol, options);
			else
				ica = ni.glm.predictor.RegressorSet.empty;
			end

			effects = [this.prCondition, this.prRegressor, this.prSeed, this.prInteraction, ica, ni.glm.predictor.ConstantTerm];
			checkNames(this);
			block = ni.glm.dm.Block.empty;
			for s=1:length(data)
				block(s) = ni.glm.dm.Block;
				block(s).name = "Scan " + s;
				block(s) = addColumn(block(s), buildFmriModel(effects, data(s), protocol(s), options));
			end
		end
	end

	methods (Access = ?ni.glm.Glm)
		function [noise, signal] = denoisingComponents (this, data, options)
			arguments
				this(1,1)		ni.glm.fmri.Paradigm %#ok<INUSA>
				data(1,1)		ni.reference.dataset.TimeSeries
				options(1,1)	ni.glm.fmri.FmriGlmOptions
			end

			ica = denoisingRegressors(data.protocol, options);
			if isempty(ica)
				noise = [];
			else
				noise = buildFmriModel(ica(1), data, data.protocol, options);
				noise = noise.columnValue;
			end
			if length(ica) < 2
				signal = [];
			else
				signal = buildFmriModel(ica(2), data, data.protocol, options);
				signal = signal.columnValue;
			end
		end
	end

	methods (Access = private)
		function predictor = allPredictorsOfInterest(this)
			predictor = [this.prCondition, this.prRegressor, this.prSeed, this.prInteraction];
			for i=1:length(this.prCondition)
				predictor = [predictor, modulations(this.prCondition(i))]; %#ok<AGROW>
			end
			predictor = predictor([predictor.ofInterest]);
		end

		function checkNames (this)
			% Names of predictors and of their columns must not be ambiguous
			predictor = allPredictorsOfInterest(this);
			name = string([predictor.name]);
			for i=find([predictor.numColumns] > 1)
				name = [name, predictor(i).name + predictor(i).columnName]; %#ok<AGROW>
			end
			[~, i] = unique(name);
			name(i) = [];
			if ~isempty(name)
				error('ni:paradigm:duplicate', 'The name "%s" indicates two different predictors.', name(1));
			end
		end

		function this = checkInteractions (this)
			predictor = [this.prCondition, this.prRegressor, this.prSeed];
			if isempty(predictor)
				this.prInteraction(:) = [];
			else
				valid = false(size(this.prInteraction));
				for i=1:length(valid)
					valid(i) = all(ismember(this.prInteraction(i).predictor, [predictor.name]));
				end
				this.prInteraction = this.prInteraction(valid);
			end
		end

		function this = checkContrasts (this)
			predictor = allPredictorsOfInterest(this);
			if isempty(predictor)
				this.prContrast(:) = [];
			else
				this.prContrast = check(this.prContrast, predictor);
			end
		end

		function this = conditionsFromProtocol (this, protocol)
			conditions = ni.glm.predictor.Condition.empty;
			for i=1:numel(protocol)
				% Filter trials
				cond = protocol(i).condition;
				if ~isempty(this.options.includeConditions)
					cond(~ismember(cond, this.options.includeConditions)) = [];
				elseif ~isempty(this.options.excludeConditions)
					cond(ismember(cond, this.options.excludeConditions)) = [];
				end

				% Filter parameters
				param = protocol(i).parameter;
				param = param(ismember(param, this.options.includeParameters));

				% Add conditions to paradigm
				if ~isempty(cond)
					[ex,idx] = ismember(cond, string([conditions.name]));
					if ~all(ex)
						conditionsToAdd = cond(~ex);
						if isequal(this.options.conditionsOfInterest, "all")
							ofInterest = true(size(conditionsToAdd));
						else
							ofInterest = ismember(conditionsToAdd, this.options.conditionsOfInterest);
						end
						conditions = [conditions, ni.glm.predictor.Condition(conditionsToAdd, ofInterest)]; %#ok<AGROW>
						[~,idx] = ismember(cond, [conditions.name]);
					end

					% Add parametric modulations to condition
					if ~isempty(param)
						paramValue = protocol(i).trialTable(:,param);
						for j=1:length(cond)
							parameterValue = table2array(paramValue(protocol(i).trialType == cond(j),:));
							hasParameter = all(isfinite(parameterValue),1) & any(diff(parameterValue,1,1),1);
							p = param(hasParameter);
							ex = ismember(p, string([conditions(idx(j)).parameter.name]));
							conditions(idx(j)).parameter = [conditions(idx(j)).parameter, ...
								ni.glm.predictor.ParametricModulation(p(~ex))];
						end
					end
				end
			end
			if ~isempty(conditions)
				% Keep the basis functions and modulations already chosen
				[ex,idx] = ismember([conditions.name], string([this.prCondition.name]));
				for i=find(ex)
					conditions(i).basisFunction = this.prCondition(idx(i)).basisFunction;
					conditions(i).timeModulation = this.prCondition(idx(i)).timeModulation;
					parameter = this.prCondition(idx(i)).parameter;
					for j=1:length(conditions(i).parameter)
						k = find([parameter.name] == conditions(i).parameter(j).name);
						if ~isempty(k)
							conditions(i).parameter(j).order = parameter(k).order;
						end
					end
				end

				[conditions.orthogonalizeParameters] = deal(this.options.orthogonalizeParameters);
				for i=1:length(conditions)
					if ~isempty(conditions(i).parameter)
						[conditions(i).parameter.meanCentering] = deal(this.options.meanCenterParameters);
					end
				end
			end
			this.condition = conditions;
		end

		function this = regressorsFromProtocol (this, protocol)
			regressors = ni.glm.predictor.RegressorSet.empty;
			regressorNames = [protocol.regressor];
			regressorNames = {regressorNames.name};
			confoundNames = [protocol.confound];
			confoundNames = {confoundNames.name};

			% Add named regressors
			valid = findRegressors(this.options.includeRegressors, regressorNames);
			for i=find(valid)
				regressors(end+1) = ni.glm.predictor.RegressorSet(this.options.includeRegressors(i), ...
					'ofInterest',	true); %#ok<AGROW>
			end

			% Add named confounds
			valid = findRegressors(this.options.includeConfounds, confoundNames);
			for i=find(valid)
				regressors(end+1) = ni.glm.predictor.RegressorSet(this.options.includeConfounds(i), ...
					'ofInterest',	false); %#ok<AGROW>
			end

			% Add global signal regressors
			if any(this.options.globalSignal == "global")
				valid = findRegressors("global_signal", confoundNames);
				if valid
					regressors(end+1) = ni.glm.predictor.RegressorSet("global_signal", ...
						'ofInterest',	false, ...
						'derivative1',	any(this.options.globalSignal == "derivative1"), ...
						'power2',		any(this.options.globalSignal == "power2"));
				end
			end
			if any(this.options.globalSignal == "csf")
				valid = findRegressors("csf", confoundNames);
				if valid
					regressors(end+1) = ni.glm.predictor.RegressorSet("csf", ...
						'ofInterest',	false, ...
						'derivative1',	any(this.options.globalSignal == "derivative1"), ...
						'power2',		any(this.options.globalSignal == "power2"));
				end
			end
			if any(this.options.globalSignal == "white_matter")
				valid = findRegressors("white_matter", confoundNames);
				if valid
					regressors(end+1) = ni.glm.predictor.RegressorSet("white_matter", ...
						'ofInterest',	false, ...
						'derivative1',	any(this.options.globalSignal == "derivative1"), ...
						'power2',		any(this.options.globalSignal == "power2"));
				end
			end

			% Add head movement regressors
			if ~isempty(this.options.motionParameters)
				valid = findRegressors(["trans_x", "trans_y", "trans_z", "rot_x", "rot_y", "rot_z"], confoundNames);
				if all(valid)
					regressors(end+1) = ni.glm.predictor.RegressorSet("motion_confounds", ...
						'regressorName',["trans_x", "trans_y", "trans_z", "rot_x", "rot_y", "rot_z"], ...
						'ofInterest',	false, ...
						'derivative1',	any(this.options.motionParameters == "derivative1"), ...
						'power2',		any(this.options.motionParameters == "power2"));
				end
			end

			% Add compCor
			if this.options.compcorNum > 0
				if this.options.compcorType == "temporal"
					desc = "t_comp_cor";
				else
					desc = "a_comp_cor";
				end
				r = regressorsMatching(desc, confoundNames);
				n = min(this.options.compcorNum, length(r));
				if n > 0
					regressors(end+1) = ni.glm.predictor.RegressorSet(desc, ...
						'regressorName', r(1:n), ...
						'ofInterest',	false);
				end
			end

			this.regressor = regressors;
		end
	end
end

function regressor = denoisingRegressors (protocol, options)
	% Add denoising (ICA)
	regressor = ni.glm.predictor.RegressorSet.empty;
	confoundNames = [protocol.confound];
	confoundNames = {confoundNames.name};
	if options.icaDenoising ~= "none"
		r = regressorsMatching("ica_noise_", confoundNames);
		if ~isempty(r)
			regressor = ni.glm.predictor.RegressorSet("ica_denoising", ...
				'regressorName',r, ...
				'ofInterest',	false);
		end
	end
	if options.icaDenoising == "nonaggressive"
		r = regressorsMatching("ica_signal_", confoundNames);
		if ~isempty(r)
			regressor(2) = ni.glm.predictor.RegressorSet("ica_denoising", ...
				'regressorName',r, ...
				'ofInterest',	false);
		end
	end
end

function valid = findRegressors (names, nameSet)
	valid = cellfun(@(x)ismember(names,x), nameSet, 'UniformOutput', false);
	valid = any(cat(1, valid{:}), 1);
end

function r = regressorsMatching (name, nameSet)
	r = nameSet{1}(startsWith(nameSet{1}, name));
	for i=2:length(nameSet)
		r = intersect(r, nameSet{i}(startsWith(nameSet{i}, name)));
	end
end
