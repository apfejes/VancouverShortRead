package src.projects.VariationDatabase.objects;


/**
 * Cosmic object - unused to date.
 * @author afejes
 * @version $Revision: 2942 $
 */
// ESCA-JAVA0136:
// ESCA-JAVA0100:
public class Cosmic {

	// ESCA-JAVA0138:
	public Cosmic(
			String Gene_name,
			String Accession_Number,
			String HGNC_ID,
			String Sample_name,
			String Primary_site,
			String Site_subtype,
			String Primary_histology,
			String Histology_subtype,
			String Mutation_ID,
			String Mutation_CDS,
			String Mutation_AA,
			String Mutation_Description,
			String Mutation_zygosity,
			String Chromosome,
			String NCBI36_genome_start,
			String NCBI36_genome_stop,
			String NCBI36_genome,
			String strand,
			String Pubmed_PMID) {
		
		
		this.Gene_name				= Gene_name;
		this.Accession_Number		= Accession_Number;
		this.HGNC_ID				= HGNC_ID;
		this.Sample_name			= Sample_name;
		this.Primary_site			= Primary_site;
		this.Site_subtype			= Site_subtype;
		this.Primary_histology		= Primary_histology;
		this.Histology_subtype		= Histology_subtype;
		this.Mutation_ID			= Mutation_ID;
		this.Mutation_CDS			= Mutation_CDS;
		this.Mutation_AA			= Mutation_AA;
		this.Mutation_Description	= Mutation_Description;
		this.Mutation_zygosity		= Mutation_zygosity;
		this.Chromosome				= Chromosome;
		this.NCBI36_genome_start	= NCBI36_genome_start;
		this.NCBI36_genome_stop		= NCBI36_genome_stop;
		this.NCBI36_genome			= NCBI36_genome;
		this.strand					= strand;
		this.Pubmed_PMID			= Pubmed_PMID;	
		
	}
	
	
	private String Gene_name;
	private String Accession_Number;
	private String HGNC_ID;
	private String Sample_name;
	private String Primary_site;
	private String Site_subtype;
	private String Primary_histology;
	private String Histology_subtype;
	private String Mutation_ID;
	private String Mutation_CDS;
	private String Mutation_AA;
	private String Mutation_Description;
	private String Mutation_zygosity;
	private String Chromosome;
	private String NCBI36_genome_start;
	private String NCBI36_genome_stop;
	private String NCBI36_genome;
	private String strand;
	private String Pubmed_PMID;
	
	public String get_gene_name() 					{return this.Gene_name;}
	public String get_Accession_Number()			{return this.Accession_Number;}
	public String get_HGNC_ID()						{return this.HGNC_ID;}
	public String get_Sample_name()					{return this.Sample_name;}
	public String get_Primary_site()				{return this.Primary_site;}
	public String get_Site_subtype()				{return this.Site_subtype;}
	public String get_Primary_histology()			{return this.Primary_histology;}
	public String get_Histology_subtype()			{return this.Histology_subtype;}
	public String get_Mutation_ID()					{return this.Mutation_ID;}
	public String get_Mutation_CDS()				{return this.Mutation_CDS;}
	public String get_Mutation_AA()					{return this.Mutation_AA;}
	public String get_Mutation_Description()		{return this.Mutation_Description;}
	public String get_Mutation_zygosity()			{return this.Mutation_zygosity;}
	public String get_Chromosome()					{return this.Chromosome;}
	public String get_NCBI36_genome_start()			{return this.NCBI36_genome_start;}
	public String get_NCBI36_genome_stop()			{return this.NCBI36_genome_stop;}
	public String get_NCBI36_genome()				{return this.NCBI36_genome;}
	public String get_strand()						{return this.strand;}
	public String get_Pubmed_PMID()					{return this.Pubmed_PMID;}

	public void set_gene_name(String A) 			{this.Gene_name = A;}
	public void set_Accession_Number(String A)		{this.Accession_Number = A;}
	public void set_HGNC_ID(String A)				{this.HGNC_ID = A;}
	public void set_Sample_name(String A)			{this.Sample_name = A;}
	public void set_Primary_site(String A)			{this.Primary_site = A;}
	public void set_Site_subtype(String A)			{this.Site_subtype = A;}
	public void set_Primary_histology(String A)		{this.Primary_histology = A;}
	public void set_Histology_subtype(String A)		{this.Histology_subtype = A;}
	public void set_Mutation_ID(String A)			{this.Mutation_ID = A;}
	public void set_Mutation_CDS(String A)			{this.Mutation_CDS = A;}
	public void set_Mutation_AA(String A)			{this.Mutation_AA = A;}
	public void set_Mutation_Description(String A)	{this.Mutation_Description = A;}
	public void set_Mutation_zygosity(String A)		{this.Mutation_zygosity = A;}
	public void set_Chromosome(String A)			{this.Chromosome = A;}
	public void set_NCBI36_genome_start(String A)	{this.NCBI36_genome_start = A;}
	public void set_NCBI36_genome_stop(String A)	{this.NCBI36_genome_stop = A;}
	public void set_NCBI36_genome(String A)			{this.NCBI36_genome = A;}
	public void set_strand(String A)				{this.strand = A;}
	public void set_Pubmed_PMID(String A)			{this.Pubmed_PMID = A;}
	
}
