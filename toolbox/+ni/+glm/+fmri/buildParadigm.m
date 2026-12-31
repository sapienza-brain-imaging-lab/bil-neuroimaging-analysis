function P = buildParadigm (protocol, options, arg)
	%BUILDPARADIGM Content of the PARADIGM method of protocols and time series

	arguments
		protocol(1,:)	ni.glm.fmri.Protocol
		options			ni.glm.fmri.ParadigmOptions {mustBeScalarOrEmpty} = ni.glm.fmri.ParadigmOptions.empty
		arg.?ni.glm.fmri.ParadigmOptions
	end

	arg = namedargs2cell(arg);
	options = ni.glm.fmri.ParadigmOptions(options, arg{:});
	P = ni.glm.fmri.Paradigm(protocol, options);
end
