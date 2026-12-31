classdef DesignMatrixSpec
	properties (GetAccess = public, SetAccess = immutable)
		X(:,:)			double {mustBeReal, mustBeFinite}
		Xname(1,:)		string
		Y(1,:)			double {mustBeReal, mustBeFinite}
		Yname(1,1)		string = "Observation"
	end

	methods
		function this = DesignMatrixSpec (dm, X)
			arguments
				dm(1,1)		ni.glm.dm.DesignMatrix
				X(:,:)		double = dm.X				% e.g. filtered and whitened
			end

			this.X = X;
			this.Xname = dm.Xname;
			this.Y = dm.Y;
			this.Yname = dm.Yname;
		end
		
		function [varargout] = show (this, ax, arg)
			arguments
				this(1,1)			ni.glm.dm.DesignMatrixSpec
				ax					{mustBeScalarOrEmpty, mustBeA(ax, ["matlab.ui.Figure","matlab.graphics.axis.Axis"])} = matlab.ui.Figure.empty
				arg.Visible(1,1)	logical = true
			end

			if isempty(ax)
				fig = uifigure(Name="Design matrix", Visible=arg.Visible);
				ax = axes(fig, 'Units', 'normalized', ...
					'OuterPosition',[0, 0, 1, 1]);
			elseif isa(ax, 'matlab.ui.Figure')
				ax.Visible = arg.Visible;
				ax = axes('Parent', ax, ...
					'Units', 'normalized', ...
					'OuterPosition',[0, 0, 1, 1]);
			else
				fig = ancestor(ax, 'figure');
				fig.Visible = arg.Visible;
			end
			delete(ax.Children);
			
			nX = this.X;
			nX = nX ./ max(abs(nX));
			nX = repmat(nX / 2 + 0.5,[1,1,3]);
			hDesMtxIm = image(ax, nX);
			hDesMtxIm.Parent = ax;
			
			ax.XAxisLocation = 'top';
			ax.XTick = 1:size(nX,2);
			ax.XTickLabel = this.Xname;
			ax.XTickLabelRotation = 60;
			ax.TickDir = 'out';
			ax.TickLength = ax.TickLength / 3;
			ax.TickLabelInterpreter = 'none';
			
			if startsWith(this.Yname, "Time")
				tr = this.Y(2) - this.Y(1);
				totTime = this.Y(end) + tr;
				t = 0:30:totTime;
				if t(end) < totTime - 10
					t = [t, totTime];
				else
					t(end) = totTime;
				end
				y = t / tr + 1;
				y = min(y, size(nX,1));
				ax.YTick = y;
				ax.YTickLabel = t;
			end
			ax.YLabel.String = this.Yname;
			
			ax.XLabel.String = "";
			ax.XLim = [0.5 size(nX,2)+0.5];
			ax.YLim = [0.5 size(nX,1)+0.5];
			
			if nargout
				varargout = {ax};
			end
		end

		function saveImage (this, fileName)
			arguments
				this(1,1)			ni.glm.dm.DesignMatrixSpec
				fileName(1,1)		string
			end

			% The SVG file is written as text: servers may not be able to open the
			% window that is needed to export graphics
			[numRows, numColumns] = size(this.X);
			height = 400;
			columnWidth = max(14, 480 / numColumns);
			width = columnWidth * numColumns;
			labelLength = 6.5 * max(strlength(this.Xname));
			left = 70;
			top = 20 + labelLength * sind(60);
			right = 20 + labelLength * cosd(60);

			[tick, tickLabel] = rowTicks(this);
			y = top + (tick - 0.5) / numRows * height;
			x = left + ((1:numColumns) - 0.5) * columnWidth;
			svg = [ ...
				sprintf("<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 %.0f %.0f' font-family='Helvetica, Arial, sans-serif' font-size='12'>", left + width + right, top + height + 20), ...
				"<rect width='100%' height='100%' fill='white'/>", ...
				sprintf("<image x='%.1f' y='%.1f' width='%.1f' height='%.1f' preserveAspectRatio='none' href='data:image/png;base64,%s'/>", left, top, width, height, encodeImage(this, columnWidth, height)), ...
				sprintf("<rect x='%.1f' y='%.1f' width='%.1f' height='%.1f' fill='none' stroke='black'/>", left, top, width, height), ...
				compose("<path d='M%.1f %.1fv-4' stroke='black'/>", x', repmat(top, numColumns, 1))', ...
				compose("<text transform='translate(%.1f %.1f) rotate(-60)'>", x' + 4, repmat(top - 8, numColumns, 1))' + escape(this.Xname) + "</text>", ...
				compose("<path d='M%.1f %.1fh-4' stroke='black'/>", repmat(left, length(y), 1), y')', ...
				compose("<text x='%.1f' y='%.1f' text-anchor='end'>%g</text>", repmat(left - 7, length(y), 1), y' + 4, tickLabel')', ...
				sprintf("<text transform='translate(18 %.1f) rotate(-90)' text-anchor='middle'>", top + height / 2) + escape(this.Yname) + "</text>", ...
				"</svg>"];
			writelines(svg, fileName);
		end
	end

	methods (Access = private)
		function [tick, label] = rowTicks (this)
			% Rows are labeled with their number, or with time in steps of 30 s
			numRows = size(this.X, 1);
			step = [1, 2, 5] .* 10 .^ (0:5)';
			step = sort(step(:));
			if startsWith(this.Yname, "Time")
				step = 30 * step;
				tr = this.Y(2) - this.Y(1);
				label = 0:step(find(numRows * tr ./ step <= 12, 1)):(numRows - 1) * tr;
				tick = label / tr + 1;
			else
				step = step(find(numRows ./ step <= 12, 1));
				tick = step:step:numRows;
				label = tick;
			end
		end

		function str = encodeImage (this, columnWidth, height)
			nX = this.X ./ max(max(abs(this.X), [], 1), realmin);
			nX = uint8(255 * (nX / 2 + 0.5));
			% Enlarged, otherwise viewers may blur the borders between cells
			nX = repelem(nX, ceil(height / size(nX,1)), ceil(columnWidth));

			fileName = tempname + ".png";
			imwrite(nX, fileName);
			file = fopen(fileName);
			str = matlab.net.base64encode(fread(file, Inf, '*uint8')');
			fclose(file);
			delete(fileName);
		end
	end
end

function str = escape (str)
	str = replace(str, ["&", "<", ">"], ["&amp;", "&lt;", "&gt;"]);
end