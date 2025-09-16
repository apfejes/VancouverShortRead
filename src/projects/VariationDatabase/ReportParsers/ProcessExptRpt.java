package src.projects.VariationDatabase.ReportParsers;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;

import src.lib.CommandLine;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;


/**
 * This class processes experimental reports to give a summary information of non synonymous mutations.
 * @author afejes
 * @version $Revision: 3445 $
 */
public class ProcessExptRpt {

	private ProcessExptRpt() {}


	private static String path_lib;
	private static String[] controls;
	private static String[] samples;
	private static String name;
	private static Log_Buffer LB;

	private static final int NS_FIELD_GENE = 7;

	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_IN_PATH	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLES	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_NAME		[ParseInput.FIELD_NAME]);
	}};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_CONTROLS	[ParseInput.FIELD_NAME]);
	}};

	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		path_lib	=					pi.get(ParseInput.PARAM_IN_PATH		[ParseInput.FIELD_NAME]);
		samples		= 					pi.get(ParseInput.PARAM_SAMPLES		[ParseInput.FIELD_NAME]).split(",");
		if (!path_lib.endsWith(System.getProperty("file.separator"))) {
			path_lib = path_lib.concat(System.getProperty("file.separator")).trim();
		}
		controls	= 					pi.get(ParseInput.PARAM_CONTROLS	[ParseInput.FIELD_NAME]).split(",");
		name 		=					pi.get(ParseInput.PARAM_NAME		[ParseInput.FIELD_NAME]);
	}




	/**
	 * @param args
	 */
	public static void main(String[] args) {
		// TODO Auto-generated method stub

		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();

		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}

		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);

		String[] CHR={"1","2","3","4","5","6","7","8","9","10","11","12",
				"13","14","15","16","17","18","19","20","21","22","X","Y","MT"};

		HashSet<String> allNormals = new HashSet<String>();
		for (String n : controls) {
			allNormals.add(n);
		}
		HashSet<String> Genes = new HashSet<String>();



		int NonSynonymous = 0;
		int NS_NoMatchNormal = 0;
		int NS_NoMN_DBSNP = 0;
		int NS_NoNormals = 0;
		int total_ns = 0;
		int total_nsnm = 0;
		int total_nsnmnds = 0;
		int total_nsnnnds = 0;



		for (String c : CHR) {

			HashSet<Integer> snpids = new HashSet<Integer>();

			FileIn fi = new FileIn(LB, path_lib + samples[0] + System.getProperty("file.separator") + c + ".snps.rpt", "\t", false);
			String[] line = null;
			boolean ns = false;
			boolean matched_normal = false;
			boolean any_normal = false;
			boolean dbsnp = false;
			int snp_id = -1;
			String gene = null;
			while ((line = fi.get_next()) != null) {
				if (!line[0].equals("")) { // ESCA-JAVA0049:
					try {
						Integer.valueOf(line[0]);
					} catch (NumberFormatException nfe) {
						continue;
					}
					if (ns) {
						NonSynonymous += 1;
						if (!matched_normal){
							NS_NoMatchNormal += 1;
							if (!dbsnp) {
								NS_NoMN_DBSNP +=1;
								if (!any_normal) {
									NS_NoNormals += 1;
									if (!Genes.contains(gene)) {
										Genes.add(gene);
									}
								}
							}
						}
					}

					snpids.add(snp_id);
					snp_id = Integer.valueOf(line[0]);
					ns = false;
					matched_normal = false;
					any_normal = false;
					dbsnp = false;


				} else {
					if (allNormals.contains(line[3])) {
						matched_normal = true;
					}
					if (line[1].equals("ns:")) {
						ns = true;
						gene = line[NS_FIELD_GENE];
						if (gene.contains("-")) {
							gene = gene.substring(0, gene.length()-4);
						}

					}
					if (line[3].startsWith("dbsnp")) {
						dbsnp = true;
					}
					if (line.length > 4 && line[4].equalsIgnoreCase("normal")) {
						any_normal = true;
					}
				}
			}
			if (ns) {
				NonSynonymous += 1;
				if (!matched_normal){
					NS_NoMatchNormal += 1;
					if (!dbsnp) {
						NS_NoMN_DBSNP +=1;
						if (!any_normal) {
							NS_NoNormals += 1;
							if (!Genes.contains(gene)) {
								Genes.add(gene);
							}

						}
					}
				}
			}
			snpids.add(snp_id);
			fi.close();


			//process other samples

			for (int s = 1; s < samples.length; s++){
				fi = new FileIn(LB, path_lib + samples[s] + System.getProperty("file.separator") + c + ".snps.rpt", "\t", false);
				ns = false;
				matched_normal = false;
				any_normal = false;
				dbsnp = false;

				while ((line = fi.get_next()) != null) {
					if (!line[0].equals("")) { // ESCA-JAVA0049:

						try {
							Integer.valueOf(line[0]);
						} catch (NumberFormatException nfe) {
							continue;
						}


						if (!snpids.contains(snp_id) && snp_id != -1 && ns) { 
							NonSynonymous += 1;
							if (!matched_normal){
								NS_NoMatchNormal += 1;
								if (!dbsnp) {
									NS_NoMN_DBSNP +=1;
									if (!any_normal) {
										NS_NoNormals += 1;
										if (!Genes.contains(gene)) {
											Genes.add(gene);
										}

									}
								}
							}
							snpids.add(Integer.valueOf(snp_id));
						}

						ns = false;
						matched_normal = false;
						any_normal = false;
						dbsnp = false;
						snp_id = Integer.valueOf(line[0]);
					} else {
						if (allNormals.contains(line[3])) {
							matched_normal = true;
						}
						if (line[1].equals("ns:")) {
							ns = true;
							gene = line[NS_FIELD_GENE];
							if (gene.contains("-")) {
								gene = gene.substring(0, gene.length()-4);
							}

						}
						if (line[3].startsWith("dbsnp")) {
							dbsnp = true;
						}
						if (line.length > 4 && line[4].equalsIgnoreCase("normal")) {
							any_normal = true;
						}
					}
				}
				if (!snpids.contains(snp_id) && snp_id != -1 && ns) {
					NonSynonymous += 1;
					if (!matched_normal){
						NS_NoMatchNormal += 1;
						if (!dbsnp) {
							NS_NoMN_DBSNP +=1;
							if (!any_normal) {
								NS_NoNormals += 1;
								if (!Genes.contains(gene)) {
									Genes.add(gene);
								}
							}
						}
					}
					snpids.add(Integer.valueOf(snp_id));
				}
			}

			LB.notice("REPORT - chr " + c);
			LB.notice("All non synonymous            : " + NonSynonymous);
			LB.notice("not in matched normal         : " + NS_NoMatchNormal);
			LB.notice("not in matced normal or dbsnp : " + NS_NoMN_DBSNP);
			LB.notice("not in any normal or dbsnp    : " + NS_NoNormals);

			total_ns += NonSynonymous;
			total_nsnm += NS_NoMatchNormal;
			total_nsnmnds += NS_NoMN_DBSNP;
			total_nsnnnds += NS_NoNormals;

			NonSynonymous = 0;
			NS_NoMatchNormal = 0;
			NS_NoMN_DBSNP = 0;
			NS_NoNormals = 0;

			fi.close();
		}

		LB.notice("REPORT - All chr");
		LB.notice("All non synonymous            : " + total_ns);
		LB.notice("not in matched normal         : " + total_nsnm);
		LB.notice("not in matced normal or dbsnp : " + total_nsnmnds);
		LB.notice("not in any normal or dbsnp    : " + total_nsnnnds);


		FileOut fo = new FileOut(LB, path_lib + name + ".genes", false);


		for (String g : Genes) {
			fo.writeln(g);
		}
		fo.close();
		LB.close();
	}

}
