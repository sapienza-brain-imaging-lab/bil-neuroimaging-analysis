classdef ColumnSet
	properties (GetAccess = public, SetAccess = private)
		predictor(1,1)		ni.glm.predictor.Predictor = ni.glm.predictor.Condition
	end
	
	properties (GetAccess = public, SetAccess = private)
		numRows(1,1)		double {mustBeInteger, mustBeNonnegative} = 0
		numColumns(1,1)		double {mustBeInteger, mustBeNonnegative} = 0
		rowIndex(1,:)		double {mustBeInteger, mustBeNonnegative}
		columnIndex(1,:)	double {mustBeInteger, mustBeNonnegative}
	end

	properties (GetAccess = public, SetAccess = private)
		columnName(1,:)		string
		columnValue(:,:)	double {mustBeReal, mustBeFinite}
		stimulus(:,:)		double {mustBeReal, mustBeFinite}
		ofInterest(1,:)		logical
	end

	methods
		function this = ColumnSet (predictor, value, stimulus)
			this.predictor		= predictor;
			this.columnName		= this.predictor.name + this.predictor.columnName;
			this.numRows		= size(value,1);
			this.numColumns		= this.predictor.numColumns;
			this.columnValue	= value;
			this.ofInterest		= repmat(predictor.ofInterest, 1, this.numColumns);
			this.rowIndex		= 1:this.numRows;
			this.columnIndex	= 1:this.numColumns;
			assert(size(this.columnValue,2) == this.numColumns);
			if nargin > 2
				this.stimulus	= stimulus;
			end
		end
	end
	
	methods (Access = ?ni.glm.dm.Block)
		function this = configureRows (this, startRow)
			if ~isempty(this)
				[this.rowIndex] = deal(startRow + (1:this(1).numRows));
			end			
		end

		function this = configureColumns (this, columnIndex)
			if ~isempty(this)
				[this.columnIndex] = columnIndex{:};
			end
		end
	end
end
