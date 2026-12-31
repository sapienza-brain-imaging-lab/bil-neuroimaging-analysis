classdef (HandleCompatible) Contrast < ni.glm.contrast.BaseContrast
	properties (GetAccess = public, SetAccess = ?io.serializer)
		predictor(1,:)			string
		weight
	end

	properties (GetAccess = public, SetAccess = {?ni.glm.contrast.Contrast, ?ni.spm12.results})
		coefficient		= []
	end

	properties (GetAccess = public, SetAccess = private)
		efficiency		= NaN
	end

	methods
		function this = Contrast (name, type, predictor, weight)
			arguments
				name(1,1)		string
				type(1,1)		ni.glm.contrast.ContrastType
				predictor(1,:)	string
				weight(:,:)		double = []
			end

			this = this@ni.glm.contrast.BaseContrast(name, type);

			assert(~isempty(predictor), 'Contrasts must have at least one predictor.');
			assert(length(unique(predictor)) == length(predictor), 'Predictors must appear only once within a contrast.');
			switch type
				case ni.glm.contrast.ContrastType.T
					assert(size(weight,2) == length(predictor), 'Length of weight vector must equal the number of predictors.');
					assert(size(weight,1) == 1, 'T-contrast weight vector must have 1 row.');
				case ni.glm.contrast.ContrastType.F
					if isempty(weight)
						weight = eye(length(predictor));
					else
						assert(size(weight,2) == length(predictor), 'Length of weight vector must equal the number of predictors.');
					end
			end

			this.predictor	= predictor;
			this.weight		= weight;
		end
	end

	methods (Access = public, Sealed)
		function that = conjunction (this, conjunctionType, arg)
			arguments
				this(1,:)				ni.glm.contrast.Contrast
				conjunctionType(1,1)	ni.glm.contrast.ConjunctionType = ni.glm.contrast.ConjunctionType.And	% Type of conjunction null: Global (Or) or Conjunction (And)
				arg.name(1,1)			string = string(missing)
			end

			if length(this) < 2
				error("Specify at least two contrasts for a conjunction.");
			end
			if ~isscalar(unique([this.type]))
				error("Contrasts within a conjunction must have the same type.");
			end
			if ~isscalar(unique(arrayfun(@(x)rank(x.weight), this)))
				error("F contrasts within a conjunction must have the same degrees of freedom.");
			end
			that = createConjunction(this, conjunctionType, arg.name);
		end
	end

	methods (Access = protected)
		function p = getComparableProperties (~)
			p = {'name','type','predictor','weight'};
		end

		function checkPredictors (this, predictor)
			if isempty(predictor)
				error('ni:glm:contrast', 'There are no predictors: no contrasts can be given.');
			else
				name = arrayfun(@(x)[x.name, x.name + x.columnName], predictor, 'UniformOutput', false);
				ex = ismember(this.predictor, [name{:}]);
				if ~all(ex)
					error('ni:glm:contrast', 'Contrast "%s" is removed: there is no predictor "%s".', this.name, this.predictor(find(~ex,1)));
				end
			end
		end

		function that = applyToDesignMatrix (this, dm)
			if isempty(dm.effects)
				that = this;
			else
				that = computeCoefficients(expand(this, dm), dm);
			end
		end

		function that = applyToResults (this, results)
			that = expand(this, results.designMatrix);
			that = arrayfun(@(c)ni.results.contrast.Contrast(c, results), that, 'UniformOutput', false);
			that = [that{:}];
		end

		function that = createConjunction (this, conjunctionType, name)
			that = ni.glm.contrast.Conjunction(this, conjunctionType, 'name', name);
		end

		function this = computeCoefficients (this, dm)
			effect	= dm.effects;
			name	= [effect.name];
			index	= [effect.index];
			valid	= false(size(this));
			for c=1:length(this)
				[ex, idx] = ismember(this(c).predictor, name);
				if ~all(ex) % Some condition may be missing in the actual trial list: exclude the contrast
					continue;
				end

				this(c).coefficient = zeros(size(this(c).weight, 1), dm.numColumns);
				for p=1:length(idx)
					j = index{idx(p)};
					this(c).coefficient(:, j) = repmat(this(c).weight(:,p) / length(j), 1, length(j));
				end
				valid(c) = true;
			end

			if any(valid)
				%e(C,X) = trace( C'*inv(X'X)*C )^-1
				st = warning('off', 'MATLAB:nearlySingularMatrix');
				x = dm.X;
				x = x' * x;
				for c=find(valid)
					this(c).efficiency = 1 / trace(this(c).coefficient / x * this(c).coefficient');
				end
				warning(st);
			end
			this = this(valid);
		end
	end

	methods (Access = ?ni.glm.contrast.BaseContrast)
		function [that, suffix] = expand (this, dm)
			% Refer the contrast to single columns of the design matrix. If its
			% predictors have more than one column, the contrast becomes an F
			% contrast on all of them; T contrasts are followed by one T
			% contrast per column
			that = ni.glm.contrast.Contrast.empty;
			suffix = string.empty;
			effect = findEffects(this, dm);
			if isempty(effect)
				return;
			end

			last = cumsum(arrayfun(@(x)length(x.name), effect));
			first = [1, last(1:end-1) + 1];
			coeff = cell(size(this.weight,1), 1);
			for i=1:length(coeff)
				used = find(this.weight(i,:));
				checkEffects(this, effect, used);
				n = max([1, arrayfun(@(x)length(x.name), effect(used))]);
				coeff{i} = zeros(n, last(end));
				for j=used
					coeff{i}(:, first(j):last(j)) = this.weight(i,j) * eye(n);
				end
			end
			coeff = cat(1, coeff{:});

			if this.type == ni.glm.contrast.ContrastType.F || size(coeff,1) == 1
				that = ni.glm.contrast.Contrast(this.name, this.type, [effect.name], coeff);
				suffix = "";
			else
				effect = effect(used);
				suffix = ["", effect(1).suffix];
				name = cat(1, effect.name);
				that = ni.glm.contrast.Contrast(this.name, "F", reshape(name', 1, []), kron(this.weight(used), eye(size(coeff,1))));
				for i=1:size(name,2)
					that(i+1) = ni.glm.contrast.Contrast(this.name + effect(1).suffix(i), "T", name(:,i)', this.weight(used));
				end
			end
		end
	end

	methods (Access = private)
		function effect = findEffects (this, dm)
			% Each name may indicate a predictor or one of its columns
			all = dm.effects;
			effect = struct('type', {}, 'columns', {}, 'suffix', {}, 'name', {});
			for i=1:length(this.predictor)
				j = find([all.predictor] == this.predictor(i));
				if isempty(j)
					j = find(arrayfun(@(x)any(x.name == this.predictor(i)), all));
					if isempty(j)
						log.warn('Contrast "%s" is skipped: there is no predictor "%s".', this.name, this.predictor(i));
						effect(:) = [];
						return;
					end
					effect(i).suffix = "";
				else
					effect(i).suffix = all(j).suffix;
				end
				effect(i).type = all(j).type;
				effect(i).columns = all(j).suffix;
				effect(i).name = this.predictor(i) + effect(i).suffix;
			end
		end

		function checkEffects (this, effect, used)
			% Effects are compared only if they are of the same kind. This is
			% not checked in contrasts that already have coefficients: older
			% results, and those of SPM, may mix them
			if ~isempty(this.coefficient)
				return;
			end
			for i=used(2:end)
				j = used(1);
				if effect(i).type ~= effect(j).type
					error('ni:glm:contrast', 'Contrast "%s" compares predictors of different types: "%s" and "%s".', ...
						this.name, this.predictor(j), this.predictor(i));
				elseif ~isequal(effect(i).columns, effect(j).columns) || ~isequal(effect(i).suffix, effect(j).suffix)
					error('ni:glm:contrast', 'Contrast "%s" compares predictors with different columns: "%s" and "%s".', ...
						this.name, this.predictor(j), this.predictor(i));
				end
			end
		end
	end
end
