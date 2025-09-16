package src.projects.MutationAnalysis.objects;

import java.util.ArrayList;

/**
 * A bioMart annotation record 
 * @author alirezak
 * @version 1.0
 */
public class BioMartAnnotRecord {

	/*
	 * 0  Ensembl Gene ID	
	 * 2  Description	
	 * 3  Chromosome Name	 
	 * 4  Gene Start (bp) 
	 * 5  Gene End (bp)	
	 * 6  Associated Gene Name	
	 * 7  Gene Biotype	
	 * 8  Associated Gene DB	
	 * 9  GO Term Accession	
	 * 10 GO Term Name	
	 * 11 GO Term Definition	
	 * 12 GO domain	
	 * 13 GOSlim GOA Description	
	 * 14 GOSlim GOA Accession(s)	
	 * 15 EntrezGene ID	
	 * 16 PUBMED ID	
	 * 17 WikiGene description	
	 * 18 Source
	 */

	private String ensemblGeneID;
	private String description;
	private String chromosome;
	private int start;
	private int end;
	private String geneName;
	private String geneBioType;
	private String GO_Accession;
	private String GO_Name;
	private String GO_Definition;
	private String GO_Domain;
	private String GOSlimDescription;	
	private String GOSlimAccession;	
	private String entrezGeneID;
	private String pubmedId;
	private String wikiGeneDescription;
	private String source;
	
	public static final int NUM_ATTRIBUTES = 17;
	
	public BioMartAnnotRecord (
			 String ensemblGeneID,
			 String description,
			 String chromosome,
			 int start,
			 int end,
			 String geneName,
			 String geneBioType,
			 String GO_Accession,
			 String GO_Name,
			 String GO_Definition,
			 String GO_Domain,
			 String GOSlimDescription,	
			 String GOSlimAccession,	
			 String entrezGeneID,
			 String pubmedId,
			 String wikiGeneDescription,
			 String source){

		this.ensemblGeneID = ensemblGeneID;
		this.geneBioType = geneBioType;
		this.description = description;
		this.GO_Accession = GO_Accession;
		this.GO_Name = GO_Name;
		this.GO_Definition = GO_Definition;
		this.GO_Domain = GO_Domain;
		this.chromosome = chromosome;
		this.start = start;
		this.end = end;
		this.pubmedId  = pubmedId;
		this.entrezGeneID = entrezGeneID;
		this.wikiGeneDescription = wikiGeneDescription;
		this.geneName = geneName;
		this.GOSlimAccession = GOSlimAccession;
		this.GOSlimDescription = GOSlimDescription;
		this.source = source;
	}


	public String getEnsemblGeneID(){
		return ensemblGeneID;
	}

	public String getGeneBioType(){
		return geneBioType;
	}
	public String getDescription(){
		return description;
	}
	public String getGO_Accession(){
		return GO_Accession;
	}
	public String getGO_Name(){
		return GO_Name;
	}
	public String getGO_Definition(){
		return GO_Definition;
	}
	public String getGO_Domain(){
		return GO_Domain;
	}
	public String getChromosome(){
		return chromosome;
	}
	public int getStart(){
		return start;
	}
	public int getEnd(){
		return end;
	}
	public String getPubmedId(){
		return pubmedId;
	}
	public String getEntrezGeneID(){
		return entrezGeneID;
	}
	public String getWikiGeneDescription(){
		return wikiGeneDescription;
	}

	public String getGeneName(){
		return geneName;
	}

	public String getSource(){
		return source;
	}
	
	public String getGOSlimAccession(){
		return GOSlimAccession;
	}

	public String getGOSlimDescription(){
		return GOSlimDescription;
	}

	
	public ArrayList <String> getAttrArrayForTable() {
		ArrayList <String> attrList = new ArrayList <String> ();
		String url = "";
		attrList.add(ensemblGeneID);
		attrList.add(geneBioType );
		attrList.add(description );
		if (GO_Accession!= null && GO_Accession.length() != 0){
			url = "\"http://amigo.geneontology.org/cgi-bin/amigo/term_details?term=" + GO_Accession + "\"";
			attrList.add("<a href=" + url + ">" + GO_Accession+ "</a>");
		} else {
			attrList.add(GO_Accession);
		}
		attrList.add(GO_Name);
		attrList.add(GO_Definition );
		attrList.add(GO_Domain );
		url = "\"http://genome.ucsc.edu/cgi-bin/hgTracks?hgHubConnect.destUrl=..%2Fcgi-bin%2FhgTracks&clade=mammal" +
				"&org=Human&db=hg18&position=chr" 
		  + chromosome + 
		  "%3A" + start + "-" + end + 
		  "&hgt.suggest=&hgt.suggestTrack=knownGene&Submit=submit&hgsid=214048747&hgt.newJQuery=1\"";
		attrList.add("<a href=" + url + ">" + chromosome+ "</a>");
		attrList.add(String.valueOf(start ));
		attrList.add(String.valueOf(end) );
		if (pubmedId != null && pubmedId.length() != 0){
			url = "\"http://www.ncbi.nlm.nih.gov/pubmed/" + pubmedId + "\"";
			attrList.add("<a href=" + url + ">" + pubmedId  + "</a>");
		} else {
			attrList.add(pubmedId);
		}

		if (entrezGeneID!= null && entrezGeneID.length() != 0){
			url = "\"http://www.ncbi.nlm.nih.gov/gene/" + entrezGeneID + "\"";
			attrList.add("<a href=" + url + ">" + entrezGeneID+ "</a>");
		} else {
			attrList.add(entrezGeneID);
		}

		attrList.add(wikiGeneDescription );
		attrList.add(geneName );

		if (GOSlimAccession!= null && GOSlimAccession.length() != 0){
			url = "\"http://amigo.geneontology.org/cgi-bin/amigo/term_details?term=" + GOSlimAccession + "\"";
			attrList.add("<a href=" + url + ">" + GOSlimAccession+ "</a>");
		} else {
			attrList.add(GOSlimAccession);
		}

		attrList.add(GOSlimDescription );
		attrList.add(source);
		return attrList;
	}

	public ArrayList <String> getAttrArray() {
		ArrayList <String> attrList = new ArrayList <String> ();
		attrList.add(ensemblGeneID);
		attrList.add(geneBioType );
		attrList.add(description );
		attrList.add(GO_Accession);
		attrList.add(GO_Name);
		attrList.add(GO_Definition );
		attrList.add(GO_Domain );
		attrList.add(chromosome);
		attrList.add(String.valueOf(start ));
		attrList.add(String.valueOf(end) );
		attrList.add(pubmedId);
		attrList.add(entrezGeneID);
		attrList.add(wikiGeneDescription );
		attrList.add(geneName );
		attrList.add(GOSlimAccession);
		attrList.add(GOSlimDescription );
		attrList.add(source);
		return attrList;
	}

	public String toString() {
		String s = "";
		for (String a:getAttrArray()){
			if (s.length() == 0){
				s = a;
			} else {
				s += "\t" + a;
			}
		}
		
		return s;
	}
	
	public static String header(){
		return 		
		"EnsemblGeneID\t"+
		"GeneBioType \t"+
		"Description \t"+
		"GO_Accession\t"+ 
		"GO_Name\t"+
		"GO_Definition \t"+
		"GO_Domain \t"+
		"Chromosome \t"+
		"Start\t"+
		"End\t"+
		"PubmedId  \t"+
		"EntrezGeneID\t"+ 
		"WikiGeneDescription \t"+
		"GeneName \t"+
		"GOSlimAccession \t"+
		"GOSlimDescription \t"+
		"Source";
 	}
}
