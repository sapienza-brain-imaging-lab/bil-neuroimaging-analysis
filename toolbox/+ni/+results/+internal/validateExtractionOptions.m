function [eoptions, soptions] = validateExtractionOptions (input, arg, earg, sarg)
	eoptions = arg.extractionOptions;
	fn = fieldnames(earg);
	for i=1:length(fn)
		eoptions.(fn{i}) = earg.(fn{i});
	end

	soptions = arg.summaryOptions;
	fn = fieldnames(sarg);
	if ~isempty(fn)
		if isempty(soptions)
			soptions = ni.region.SummaryOptions;
		end
		for i=1:length(fn)
			[soptions.(fn{i})] = deal(sarg.(fn{i}));
		end
	end

	if ~isempty(soptions)
		if isa(input, 'ni.region.Region')
			n = numel(input);
		else
			n = 1;
		end
		if isscalar(soptions) && n > 1
			soptions = repmat(soptions, 1, n);
		end
		if length(soptions) > 1 && length(soptions) ~= n
			error('Given %d regions, you must specify either 1 or %d summary options, not %d.', n, n, length(soptions));
		end
	end
end