classdef (Abstract) Predictor < matlab.mixin.Heterogeneous & mixin.comparable
	properties (GetAccess = public, SetAccess = private)
		type(1,1)			ni.glm.predictor.PredictorType = "Condition"
	end
	
	properties (GetAccess = public, SetAccess = private)
		name(1,1)			string = "predictor"
	end
	
	properties (GetAccess = public, SetAccess = protected)
		ofInterest(1,1)		logical = true
	end
	
	properties (GetAccess = public, SetAccess = private, Dependent)
		numColumns(1,1)		double {mustBeInteger, mustBePositive}
	end
	
	properties (GetAccess = public, SetAccess = protected)
		columnName(1,:)		string = ""
	end
	
	properties (Access = private)
		prName				= "predictor"
	end
	
	methods
		function this = Predictor (type, varargin)
			if nargin > 1
				if isa(varargin{1}, class(this))
					this = varargin{1};
				else
					name = string(varargin{1});
					if isscalar(name)
						this.name = name;
					else
						this = repmat(this, size(name));
						n = numel(name);
						for i=1:n
							this(i).name = name(i);
						end
					end
				end
			end
			if nargin > 2
				if isscalar(varargin{2})
					[this.ofInterest] = deal(varargin{2});
				else
					f = num2cell(varargin{2});
					[this.ofInterest] = f{:};
				end
			end
			if nargin > 1
				[this.type] = deal(type);
			end
		end
		
		function numColumns = get.numColumns (this)
			numColumns = length(this.columnName);
		end
	end
	
	methods (Sealed)
		function column = buildBasicModel (predictor, value)
			arguments
				predictor(1,:)		ni.glm.predictor.Predictor
				value(:,:)			double
			end

			assert(isequal(size(value,2), length(predictor)), 'Matrix dimensions should agree.');
			column = ni.glm.dm.ColumnSet.empty;
			for i=1:length(predictor)
				column = [column, getBasicModel(predictor(i), value(:,i))]; %#ok<AGROW> 
			end
		end

		function column = buildFmriModel (predictor, data, protocol, options)
			arguments
				predictor(1,:)		ni.glm.predictor.Predictor
				data(1,1)			ni.reference.dataset.TimeSeries
				protocol(1,1)		ni.glm.fmri.Protocol
				options(1,1)		ni.glm.fmri.FmriGlmOptions
			end
			
			interactions = [predictor.type] == ni.glm.predictor.PredictorType.Interaction;
			column = ni.glm.dm.ColumnSet.empty;
			for i=find(~interactions)
				column = [column, getFmriModel(predictor(i), data, protocol, options)]; %#ok<AGROW> 
			end
			for i=find(interactions)
				column = [column, getFmriModel(predictor(i), data, column)]; %#ok<AGROW> 
			end
		end
	end
	
	methods (Access = protected)
		function column = getBasicModel (this, ~) %#ok<STOUT>
			error('A %s predictor cannot be used in a basic model.', this.type);
		end

		function column = getFmriModel (this, ~, ~) %#ok<STOUT>
			error('A %s predictor cannot be used in an fMRI model.', this.type);
		end
	end

	methods (Access = protected, Sealed)
		function e = compareObjects (this, that)
			e = [this.type] == [that.type];
			e(e) = compareObjects@mixin.comparable(this(e), that(e));
		end

		function [b,c] = uniqueObjects (this, varargin)
			[b,c] = uniqueObjects@mixin.comparable(this, varargin{:});
		end
	end
end
