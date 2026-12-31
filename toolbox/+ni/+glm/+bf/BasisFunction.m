classdef (Abstract) BasisFunction < matlab.mixin.Heterogeneous & mixin.comparable & mixin.serializable
	properties (GetAccess = public, SetAccess = ?io.serializer)
		type(1,1)			ni.glm.bf.BasisFunctionType = "CanonicalHRF"
	end

	properties (GetAccess = public, SetAccess = protected)
		numColumns(1,1)		double {mustBeInteger, mustBePositive} = 1
		column(1,:)			string
	end

	methods (Access = protected)
		function this = BasisFunction
			c = class(this);
			j = find(c == '.', 1, 'last');
			[this.type] = deal(c(j+1:end));
		end
	end

	methods (Static)
		function bf = create (type)
			if isa(type, 'ni.glm.bf.BasisFunction')
				bf = type;
				return;
			end
			if ischar(type) || iscellstr(type) || isstring(type)
				type = ni.glm.bf.BasisFunctionType(type);
			end
			if ~isa(type, 'ni.glm.bf.BasisFunctionType')
				error('ni:glm:basisfuncion', 'Invalid basis function type.');
			end
			if isempty(type)
				bf = ni.glm.bf.CanonicalHRF.empty;
			end
			for i=1:numel(type)
				bf(i) = feval("ni.glm.bf." + string(type(i)));
			end
		end
	end

	methods (Access = public, Sealed)
		function bf = get (this, tr, resolution)
			dt = tr / resolution;
			if isscalar(this)
				bf = getBf(this, dt, resolution);
				bf = spm_orth(bf);
			else
				bf = arrayfun(@(x)getBf(x, dt, resolution), this, 'UniformOutput', false);
				bf = cellfun(@spm_orth, bf, 'UniformOutput', false);
			end
		end
	end

	methods (Access = ?ni.glm.predictor.Predictor)
		function suffix = columnSuffix (this)
			% What distinguishes the columns of a predictor: nothing, if single
			if this.numColumns == 1
				suffix = "";
			else
				suffix = this.column;
			end
		end
	end

	methods (Access = protected, Abstract)
		bf = getBf (this, xBF)
	end

	methods (Access = protected, Static)
		function this = constructObject (decoder)
			if isfield(decoder.Properties, "type")
				this = ni.glm.bf.BasisFunction.create(decoder.Properties.type);
				decoder.Properties = rmfield(decoder.Properties, "type");
			else	% Default values are not saved
				this = ni.glm.bf.CanonicalHRF;
			end
		end
	end
end
