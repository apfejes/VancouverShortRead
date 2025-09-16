package src.projects.MutationAnalysis.objects;

public enum VERIFICATION_TYPE {
	GERMLINE, // a germline variation (seen in both cancer and normal)
	GERMLINE_PUTATIVE, //most likely a somatic variation
	SOMATIC, // a somatic variation (seen in cancer but not normal) 
	SOMATIC_PUTATIVE, //most likely a somatic variation 
	RNA_EDIT, // an RNA edit (seen in cancer tarnscriptome but not its matched genome)
	RNA_EDIT_PUTATIVE, // most likely an RNA edit
	SEEN_STRONG, //strongly seen in cancer but the data in the matched normal is not available to decide.
	SEEN_WEAK, //weakly seen in cancer but the data in the matched normal is not available to decide.
	//UNKNOWN,  
	NOT_SEEN, //not seen in the cancer sample either.
	NO_DATA; //no data available to decide. 
}
