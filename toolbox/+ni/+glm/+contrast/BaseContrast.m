classdef (HandleCompatible) BaseContrast < matlab.mixin.Heterogeneous & mixin.serializable & mixin.comparable
	properties (GetAccess = public, SetAccess = ?io.serializer)
		name
		type
	end

	methods (Access = protected)
		function this = BaseContrast (name, type)
			arguments
				name(1,1)		string
				type(1,1)		ni.glm.contrast.ContrastType
			end

			this.name		= name;
			this.type		= type;
		end
	end

	methods (Access = public, Sealed)
		function [varargout] = check (this, predictor)
			arguments
				this(1,:)		ni.glm.contrast.BaseContrast
				predictor(1,:)	ni.glm.predictor.Predictor
			end

			if nargout == 0
				for i=1:numel(this)
					checkPredictors(this(i), predictor);
				end
			else
				isValid = true(size(this));
				for i=1:numel(this)
					try
						checkPredictors(this(i), predictor);
					catch err
						log.warn('%s', err.message);
						isValid(i) = false;
					end
				end
				varargout = {this(isValid)};
			end
		end

		function that = apply (this, toWhat)
			if isa(toWhat, 'ni.glm.Glm')
				that = applyAllToDesignMatrix(this, [toWhat.designMatrix]);
			elseif isa(toWhat, 'ni.glm.dm.DesignMatrix')
				that = applyAllToDesignMatrix(this, toWhat);
			else
				that = applyAllToResults(this, toWhat);
			end
		end

		function flag = isConjunction (this)
			flag = arrayfun(@(x)isa(x, 'ni.glm.contrast.Conjunction'), this);
		end

		function T = table (this)
			T = table([this.name]', [this.type]', 'VariableNames', ["Name","Type"]);
		end

		function disp (this)
			if numel(this) > 1
				disp(table(this));
			else
				builtin('disp', this);
			end
		end
	end

	methods (Access = public)
		function results = save (this, fileName, results, what, arg)
			arguments
				this(1,:)				ni.glm.contrast.BaseContrast
				fileName(1,:)			string {mustBeNonzeroLengthText}
				results(1,1)			{mustBeA(results, ["string","char","ni.results.Results"])}
				what(1,1)				string {mustBeMember(what, ["amplitude", "stats"])} = "stats"
				arg.keepExisting(1,1)	logical = false
				arg.json(1,1)			logical = false
				arg.task(1,1)			string = string(missing)
				arg.thresholded(1,1)	logical = true
			end

			assert(length(this) == length(fileName), 'Matrix dimensions must agree.');
			if arg.keepExisting
				mustCreate = ~isfile(fileName);
			else
				mustCreate = true(size(fileName));
			end
			if any(mustCreate)
				if ~isa(results, 'ni.results.Results')
					results = ni.load.results(results);
				end
				for c=find(mustCreate)
					C = getContrast(results, this(c));
					if ~isempty(C)
						io.mkdir(fileparts(fileName(c)));
						if isConjunction(C)
							save(C, fileName(c), json=arg.json, task=arg.task, thresholded=arg.thresholded);
						else
							save(C, fileName(c), what, json=arg.json, task=arg.task, thresholded=arg.thresholded);
						end
					end
				end
			end
		end
	end

	methods (Access = {?ni.results.contrast.ContrastResults, ?ni.results.contrast.Conjunction}, Sealed)
		function [Vcon, Vspm] = evaluate (this, betas, resMS)
			Vcon	= zeros(length(this), size(betas,2));
			Vspm	= NaN(length(this), size(betas,2));
			for i=1:length(this)
				[Vcon(i,:), Vspm(i,:)] = evaluateContrast(this(i), betas, resMS);
			end
		end
	end

	methods (Access = private, Sealed)
		function that = applyAllToDesignMatrix (this, dm)
			arguments
				this(1,:)		ni.glm.contrast.BaseContrast
				dm(1,1)			ni.glm.dm.DesignMatrix
			end

			that = arrayfun(@(c)applyToDesignMatrix(c,dm), this, 'UniformOutput', false);
			that = [that{:}];
			if isempty(that)
				that = ni.glm.contrast.Contrast.empty;
			end
		end

		function that = applyAllToResults (this, results)
			arguments
				this(1,:)		ni.glm.contrast.BaseContrast
				results(1,1)	ni.results.Results
			end

			that = arrayfun(@(c)applyToResults(c,results), this, 'UniformOutput', false);
			that = [that{:}];
			if isempty(that)
				that = ni.results.contrast.Contrast.empty;
			end
		end
	end

	methods (Access = protected)
		function [Vcon, Vspm] = evaluateContrast (~, ~, ~)
			Vcon = NaN;
			Vspm = NaN;
		end
	end

	methods (Access = public, Static)
		function this = contrastFromJson (obj)
			if ~isstruct(obj)
				obj = jsondecode(obj);
			end
			if ~iscell(obj)
				obj = num2cell(obj);
			end
			this = cell(size(obj));
			for i=1:length(obj)
				assert(isstruct(obj{i}) && isscalar(obj), 'Wrong object type in the JSON string.');
				if isfield(obj{i}, 'contrasts')
					this{i} = conjunctionFromStruct(obj{i});
				else
					this{i} = contrastFromStruct(obj{i});
				end
			end
			this = [this{:}];

			function C = conjunctionFromStruct (obj)
				if iscell(obj.contrasts)
					C = cellfun(@contrastFromStruct, obj.contrasts, 'UniformOutput', false);
				else
					C = arrayfun(@contrastFromStruct, obj.contrasts, 'UniformOutput', false);
				end
				C = conjunction([C{:}], obj.conjunctionType, 'name', obj.name);
			end

			function C = contrastFromStruct (obj)
				w = obj.weights;
				if iscolumn(w)
					w = w';
				end
				C = ni.glm.contrast.Contrast(obj.name, obj.type, obj.predictors, w);
			end
		end
	end

	methods (Access = protected, Abstract)
		checkPredictors (this, predictor)
		that = applyToDesignMatrix (this, dm)
		that = applyToResults (this, results)
	end

	methods (Access = protected, Static)
		function this = constructObject (decoder)
			if isfield(decoder.Properties, "weight")	% Vectors are always read as columns
				decoder.Properties.weight = reshape(decoder.Properties.weight, [], length(decoder.Properties.predictor));
			end
			if isfield(decoder.Properties, "contrast")
				C1 = ni.glm.contrast.Contrast("name1", "T", "predictor", 1);
				C2 = ni.glm.contrast.Contrast("name2", "T", "predictor", 1);
				this = conjunction([C1,C2]);
			else
				this = ni.glm.contrast.Contrast("name", "T", "predictor", 1);
			end
		end
	end
end
