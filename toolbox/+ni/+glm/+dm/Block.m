classdef Block
	properties (Access = public)
		name(1,1)			string
	end
	
	properties (GetAccess = public, SetAccess = private)
		column(1,:)			ni.glm.dm.ColumnSet
	end
	
	properties (GetAccess = public, SetAccess = private)
		numRows(1,1)		double {mustBeInteger, mustBeNonnegative} = 0
	end
	
	properties (GetAccess = public, SetAccess = private, Dependent)
		rowIndex
	end
	
	properties (GetAccess = public, SetAccess = private)
		numColumns(1,1)		double {mustBeInteger, mustBeNonnegative} = 0
	end
	
	properties (GetAccess = public, SetAccess = private, Dependent)
		columnIndex
		columnName
		columnValue
		ofInterest(1,:)		logical
	end
	
	properties (Access = private)
		startRow(1,1)		double {mustBeInteger, mustBeNonnegative} = 0
	end
	
	methods
		function this = Block
		end
		
		function this = addColumn (this, varargin)
			narginchk(2,3);
			if nargin == 2
				this = addColumnSet(this, varargin{:});
			else
				this = makeColumnSet(this, varargin{:});
			end
		end
		
		function rowIndex = get.rowIndex (this)
			rowIndex = this.startRow + (1:this.numRows);
		end
		
		function columnIndex = get.columnIndex (this)
			columnIndex = [this.column.columnIndex];
		end
		
		function columnName = get.columnName (this)
			columnName = string([this.column.columnName]);
			if strlength(this.name)
				columnName = this.name + " " + columnName;
			end
		end
		
		function columnValue = get.columnValue (this)
			columnValue = [this.column.columnValue];
		end
		
		function ofInterest = get.ofInterest (this)
			ofInterest = [this.column.ofInterest];
		end
	end
	
	methods (Access = private)
		function this = addColumnSet (this, column)
			arguments
				this(1,1)		ni.glm.dm.Block
				column(1,:)		ni.glm.dm.ColumnSet
			end
			
			if isempty(column)
				return;
			end
			if isempty(this.column)
				this.numRows = column(1).numRows;
			end
			j = find(this.numRows ~= [column.numRows], 1);
			if ~isempty(j)
				error("The added column(s) have %d rows, but they should have %d.", ...
					column(j).numRows, this.column(1).numRows);
			end

			this.column		= [this.column, column];
			this.numColumns = sum([this.column.numColumns]);
			this = configureColumns(this, true);
		end
		
		function this = makeColumnSet (this, predictor, value)
			arguments
				this(1,1)		ni.glm.dm.Block
				predictor(1,1)	ni.glm.predictor.Predictor
				value(:,:)		double {mustBeReal, mustBeFinite}
			end

			this = addColumnSet(this, ni.glm.dm.ColumnSet(predictor, value));
		end
	end
	
	methods (Access = ?ni.glm.dm.DesignMatrix)
		function this = configure (this, scanSpecificEffects)
			nr = [0, cumsum([this.numRows])];
			for i=1:length(this)
				this(i).startRow = nr(i);
				this(i).column = configureRows(this(i).column, nr(i));
			end
			this = configureColumns(this, scanSpecificEffects);
		end
	end

	methods (Access = private)
		function this = configureColumns (this, scanSpecificEffects)
			[intColumn, intIndex] = findColumnsOfInterest({this.column}, true);
			[noIntColumn, noIntIndex] = findColumnsOfInterest({this.column}, false);

			if scanSpecificEffects
				[colIndex, n] = assignColumnIndices([intColumn.numColumns], 0);
			else
				[~,j,intIndex2] = unique([intColumn.predictor], 'stable');
				intColumn2 = intColumn(j);
				[colIndex, n] = assignColumnIndices([intColumn2.numColumns], 0);
				colIndex = colIndex(intIndex2);
			end
			intColumn = configureColumns(intColumn, colIndex);

			colIndex = assignColumnIndices([noIntColumn.numColumns], n);
			noIntColumn = configureColumns(noIntColumn, colIndex);

			this = reassignColumns(this, [intColumn, noIntColumn], [intIndex, noIntIndex]);
		end

		function this = reassignColumns(this, columns, indices)
			for i=1:length(this)
				j = indices(2,:) == i;
				this(i).column(indices(1,j)) = columns(j);
			end
		end
	end
end

function [selected, index] = findColumnsOfInterest (column, value)
	[selected, index] = arrayfun(@findColumnsOfInterestInOneBlock, 1:length(column), 'UniformOutput', false);
	selected = cat(2, selected{:});
	index = cat(2, index{:});

	function [selected, index] = findColumnsOfInterestInOneBlock (i)
		index = find(arrayfun(@(x)x.ofInterest(1), column{i}) == value);
		selected = column{i}(index);
		if ~isempty(index)
			index(2,:) = i;
		end
	end
end

function [colindex, n] = assignColumnIndices (count, startIndex)
	ncol = startIndex + [0, cumsum(count)];
	colindex = arrayfun(@(x,y)(x+1):y, ncol(1:end-1), ncol(2:end), 'UniformOutput', false);
	n = ncol(end);
end
