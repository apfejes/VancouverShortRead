package src.projects.VariationDatabase;

import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.IterableIterator;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.lib.objects.SNP;
import src.lib.objects.Tuple;
import src.projects.VariationDatabase.libs.IndelsInRegion;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;
import src.projects.VariationDatabase.objects.EnsemblMaps;
import src.projects.VariationDatabase.objects.SNPRecord;


/**
 * Get Snps from Variation database, filtering out those that are found in the normals.
 * @author afejes
 * @renamed Get_SNPs_Subtract_Normals
 * @version $Revision: 3078 $
 *
 */
// ESCA-JAVA0100:
public class getComplexHetrozygous {

	private getComplexHetrozygous() {}
	
	private static String psql_file;
	private static String db_name;
	private static String conf_file;
	private static String out_file;
	@SuppressWarnings("unused")
	private static int min_obs;
	@SuppressWarnings("unused")
	private static float min_percent;
	private static String sample1;
	private static String sample2;
	private static boolean sampledb;
	
	private static final int OUTPUT_FREQ = 5000;
	private static final int FIELD_SIX = 6;
	private static final float HET_CUTOFF = 0.9f;
	private static Log_Buffer LB = null;
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_LIB		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_LIB2		[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_MINOBS		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLEDB	[ParseInput.FIELD_NAME]);
		
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 	= 					pi.get(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		db_name		= 					pi.get(ParseInput.PARAM_DB_NAME			[ParseInput.FIELD_NAME]);
		conf_file 	= 					pi.get(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		out_file	= 					pi.get(ParseInput.PARAM_OUT_FILE		[ParseInput.FIELD_NAME]); 
		min_obs	 	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_percent = Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
		sample1		=  					pi.get(ParseInput.PARAM_LIB				[ParseInput.FIELD_NAME]); 
		sample2		=	 				pi.get(ParseInput.PARAM_LIB2			[ParseInput.FIELD_NAME]); 
		sampledb 	= 					pi.get_flag(ParseInput.PARAM_SAMPLEDB	[ParseInput.FIELD_NAME]);
	}
	
	
	
	private static void process_ids(PSQLutils psqlu, String query, HashSet<Integer> map) {
		ResultSet r = psqlu.select_statement(query);
		while (PSQLutils.do_next(r)) {
			int i = PSQLutils.get_field_Integer(r, 1);
			if (!map.contains(i)) {
				map.add(i);
			} else {
				LB.error("duplicate id found using query:");
				LB.error(query);
			}
		}
		PSQLutils.close_resultset(r);
		
	}
	
	/*private static void process_remove_dupl(HashSet<Integer> map1, HashSet<Integer> map2) {
		ArrayList<Integer> list = new ArrayList<Integer>();			//throw out those found in both.
		for (Integer j : map1) {
			if (map2.contains(j)){
				list.add(j);
				map2.remove(j);
			}
		}
		for (Integer j : list) {
			map1.remove(j);
		}
		list.clear();
	}*/
	
	private static void process_remove_uniq(HashSet<Integer> map1, HashSet<Integer> map2) {
		ArrayList<Integer> list = new ArrayList<Integer>();			//throw out those found in both.
		for (Integer j : map1) {
			if (!map2.contains(j)){
				list.add(j);
			}
		}
		for (Integer j : list) {
			map1.remove(j);
		}
		list.clear();
		for (Integer j : map2) {
			if (!map1.contains(j)){
				list.add(j);
			}
		}
		for (Integer j : list) {
			map2.remove(j);
		}
	}
	
	
	
	/**
	 * 
	 * @param sir
	 * @param map
	 */
	@SuppressWarnings("static-access")
	private static void process_rarity_filter(SNPsInRegion sir, HashSet<Integer> map) {
		ArrayList<Integer> list = new ArrayList<Integer>();
		for (Integer j : map) {


			//TODO: Replace get cancer normal count.
			
			// ESCA-JAVA0079:
			Tuple<Integer, Integer> t = sir.getCancerNormalCount(j);  //cancer,normal
			if (t.get_second() > 20) {
				list.add(j);
			}
			/*if (t.get_first() + t.get_second() > 50) {
				list.add(j);
			}*/
		}
		for (Integer j : list) {
			map.remove(j);
		}
		list.clear();
	}
	
	private static void process_hethomo_filter(SNPsInRegion sir, HashSet<Integer> map, 
			int libID1, int libID2) {
		ArrayList<Integer> list = new ArrayList<Integer>();
		for (Integer j : map) {
			Tuple<Integer, Integer> t1 = sir.getVarTotalCount(j, libID1);  //cancer,normal
			if ((float)t1.get_first()/t1.get_second() > HET_CUTOFF ) {
				list.add(j);
				continue;
			}
			Tuple<Integer, Integer> t2 = sir.getVarTotalCount(j, libID2);  //cancer,normal
			if ((float)t2.get_first()/t2.get_second() > HET_CUTOFF ) {
				list.add(j);
			}
		}
		for (Integer j : list) {
			map.remove(j);
		}
		list.clear();
	}
	
	
	
	private static int process_snv(int count, HashSet<Integer> smap, HashMap<String, 
			ArrayList<SNPRecord>> gsmap, EnsemblMaps ENSmap) {
		for (Integer j : smap) {
			count +=1; if (count % OUTPUT_FREQ == 0) {LB.notice(count +" variants processed");}
			SNP s = SNPsInRegion.get_snv(j);
			SNPRecord sr = s.toSNPRecord();
			ArrayList<String> summary = SNPsInRegion.getSNVsummary(ENSmap, sr);
			//LB.debug(sr.toString());
			for (String st : summary) {    // ESCA-JAVA0049: Ignore nested depth warning.
				if (st.startsWith("ns:")) {
				
					String[] fields = st.split("\t");
					String transc =  fields[FIELD_SIX];
					String gene = null;
					if (transc.indexOf("-") != -1) {
						gene = transc.substring(0,transc.indexOf("-"));
					} else {
						gene = transc;
					}
					ArrayList<SNPRecord> a = null;
					if (gsmap.containsKey(gene)) {	//to convert this back to "by transcript", replace "gene" with "transc" and  
						 a = gsmap.get(gene);
						 if (!a.contains(sr)) {		//comment out this duplicate checking statement, which becomes unnecessary.
							 a.add(sr);
							 gsmap.put(gene, a);	//do the same thing for indels below (2 functions).
						 }
					} else {
						a = new ArrayList<SNPRecord>();
						a.add(sr);
						gsmap.put(gene, a);
					}
					//LB.debug("Transc = " + transc);
				} else if (st.startsWith("jx:")) {		//jx:    MAP4-205        3       47888411        47888594
					String[] fields = st.split("\t");
					String transc =  fields[1];
					String gene = null;
					if (transc.indexOf("-") != -1) {
						gene = transc.substring(0,transc.indexOf("-"));
					} else {
						gene = transc;
					}
					ArrayList<SNPRecord> a = null;
					if (gsmap.containsKey(gene)) {	//to convert this back to "by transcript", replace "gene" with "transc" and 
						 a = gsmap.get(gene);
						 if (!a.contains(sr)) {		//comment out this duplicate checking statement, which becomes unnecessary.
							 a.add(sr);
							 gsmap.put(gene, a);	//do the same thing for indels below (2 functions).
						 }
					} else {
						a = new ArrayList<SNPRecord>();
						a.add(sr);
						gsmap.put(gene, a);
					}
					//LB.debug("Transc = " + transc);
				} else {
					//LB.debug(st);
				}
			}
		}
		return count;
	}
	private static int process_ins(int count, HashSet<Integer> imap, HashMap<String, ArrayList<Indel>> gimap, EnsemblMaps ENSmap) {
		for (Integer j : imap) {
			count +=1; if (count % OUTPUT_FREQ == 0) {LB.notice(count +" variants processed");}
			Indel i = IndelsInRegion.getInsertion(j);
			ArrayList<String> summary = IndelsInRegion.geTranscrOverlapingIndels(i, ENSmap);	
			//LB.debug("Indel Summary" + i.toString());
			for (String st : summary) {
				String[] fields = st.split("\t"); 
				String transc = fields[1];
				String gene = null;
				if (transc.indexOf("-") != -1) {
					gene = transc.substring(0,transc.indexOf("-"));
				} else {
					gene = transc;
				}
				ArrayList<Indel> a = null;
				if (gimap.containsKey(gene)) {
					a = gimap.get(gene);
					if (!a.contains(i)) {
						a.add(i);
						gimap.put(gene, a);
					}
				} else {
					a = new ArrayList<Indel>();
					a.add(i);
					gimap.put(gene, a);
				}
				
	//			LB.debug(st);
			}
		}
		return count;
	}
	private static int process_del(int count, HashSet<Integer> dmap, HashMap<String, ArrayList<Indel>> gimap, EnsemblMaps ENSmap) {
		for (Integer j : dmap) {
			count +=1; if (count % OUTPUT_FREQ == 0) {LB.notice(count +" variants processed");}
			Indel i = IndelsInRegion.getDeletion(j);
			ArrayList<String> summary = IndelsInRegion.geTranscrOverlapingIndels(i, ENSmap);	
			//LB.debug("Indel Summary" + i.toString());
			for (String st : summary) {
				String[] fields = st.split("\t"); 
				String transc = fields[1];
				String gene = null;
				if (transc.indexOf("-") != -1) {
					gene = transc.substring(0,transc.indexOf("-"));
				} else {
					gene = transc;
				}
				ArrayList<Indel> a = null;
				if (gimap.containsKey(gene)) {
					a = gimap.get(gene);
					if (!a.contains(i)) {
						a.add(i);
						gimap.put(gene, a);
					}
				} else {
					a = new ArrayList<Indel>();
					a.add(i);
					gimap.put(gene, a);
				}
	//			LB.debug(st);
			}
		}
		return count;
	}
	
	private static void process_tranc_list_SNV(HashMap<String, ArrayList<SNPRecord>> gsmap, 
			HashMap<String, Integer> transc_list) {
		Iterator<String> keys = gsmap.keySet().iterator();
		IterableIterator<String> all_keys = new IterableIterator<String>(keys);
		for (String k : all_keys) {
			int t = gsmap.get(k).size();
			if (!transc_list.containsKey(k)) {
				transc_list.put(k, t);
			} else {
				Integer i = transc_list.get(k);
				i += t;
				transc_list.put(k, i);
			}
		}
	}

	private static void process_tranc_list_Indel(HashMap<String, ArrayList<Indel>> gimap, 
			HashMap<String, Integer> transc_list) {
		Iterator<String> keys = gimap.keySet().iterator();
		IterableIterator<String> all_keys = new IterableIterator<String>(keys);
		for (String k : all_keys) {
			int t = gimap.get(k).size();
			if (!transc_list.containsKey(k)) {
				transc_list.put(k, t);
			} else {
				Integer i = transc_list.get(k);
				i += t;
				transc_list.put(k, i);
			}
		}
	}
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Get SNVs Subtract Normals", "$Revision: 3078 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}

		parse_input(Variables);										//interprets command line args.
		assert(Variables != null);

		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");	// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);
		IndelsInRegion.setPSQLutils(psqlu);

		
		
		//get library_ids for two libraries;
		int libID1 = psqlu.get_library_id(sample1);
		int libID2 = psqlu.get_library_id(sample2);
		
		//create Hashmaps to put them in:
		HashSet<Integer> smap1 = new HashSet<Integer>();
		HashSet<Integer> smap2 = new HashSet<Integer>();
		
		HashSet<Integer> imap1 = new HashSet<Integer>();
		HashSet<Integer> imap2 = new HashSet<Integer>();
		
		HashSet<Integer> dmap1 = new HashSet<Integer>();
		HashSet<Integer> dmap2 = new HashSet<Integer>();
		
		//get snp ids that are not in both of the samples
		LB.notice("Retrieving SNP and Indel IDs from database.");
		String q_id = "Select snp_id from observations where library_id = " + libID1;
		process_ids(psqlu, q_id, smap1);
		q_id = "Select snp_id from observations where library_id = " + libID2;
		process_ids(psqlu, q_id, smap2);
		q_id = "Select ins_id from obs_ins where library_id = " + libID1 + " and indel_obs > 4";
		process_ids(psqlu, q_id, imap1);
		q_id = "Select ins_id from obs_ins where library_id = " + libID2 + " and indel_obs > 4";
		process_ids(psqlu, q_id, imap2);
		q_id = "Select del_id from obs_del where library_id = " + libID1 + " and indel_obs > 4";
		process_ids(psqlu, q_id, dmap1);
		q_id = "Select del_id from obs_del where library_id = " + libID2 + " and indel_obs > 4";
		process_ids(psqlu, q_id, dmap2);

		LB.notice("(" + sample1 + "/" + sample2 +") \tSNVs: (" + smap1.size() +"/" + smap2.size() + ")" +
				"\tIns: (" + imap1.size() +"/" + imap2.size() + ")" + 
				"\tDels: (" + dmap1.size() +"/" + dmap2.size() + ")");

		LB.notice("Removing SNVs not common to " + sample1 + " and " + sample2);

		/*process_remove_dupl(smap1, smap2);
		process_remove_dupl(imap1, imap2);
		process_remove_dupl(dmap1, dmap2);
		*/
		
		process_remove_uniq(smap1, smap2);  // these are symmetrical functions, even though we don't care about smap2/imap2/dmap2.
		process_remove_uniq(imap1, imap2);	// they could be made non-symmetrical to save time, but they may 
		process_remove_uniq(dmap1, dmap2);  // be needed later in symmetric form.
		
		smap2.clear(); //at this point, smap1 and smap2 should be identical. 
		imap2.clear(); //at this point, smap1 and smap2 should be identical.
		dmap2.clear(); //at this point, smap1 and smap2 should be identical.
				
		LB.notice("\tSNVs: " + smap1.size()+
				"\tIns: " + imap1.size()+ 
				"\tDels: " + dmap1.size());
		
		LB.notice("Running Rarity filters on SNVs only");
		
		process_rarity_filter(sir, smap1);

		LB.notice("\tSNVs: " + smap1.size()+
				"\tIns: " + imap1.size()+ 
				"\tDels: " + dmap1.size());
		
		LB.notice("Running Homozygous filter on SNV only");
		
		process_hethomo_filter(sir, smap1, libID1, libID2);

		
		HashMap<String, ArrayList<SNPRecord>> gsmap = new HashMap<String, ArrayList<SNPRecord>>();  //gene -> snpid
		//HashMap<String, ArrayList<SNPRecord>> gsmap2 = new HashMap<String, ArrayList<SNPRecord>>();
		HashMap<String, ArrayList<Indel>> gimap = new HashMap<String, ArrayList<Indel>>();  //gene -> indel
		//HashMap<String, ArrayList<Indel>> gimap2 = new HashMap<String, ArrayList<Indel>>();
		
		LB.debug ("Retrieving Transcripts for snv/indel");
		int count = 0;
		
		count = process_snv(count, smap1, gsmap, map);
		//count = process_snv(count, smap2, gsmap2, map);

		count = process_ins(count, imap1, gimap, map);
		//count = process_ins(count, imap2, gimap2, map);

		count = process_del(count, dmap1, gimap, map);
		//count = process_del(count, dmap2, gimap2, map);
		
		LB.notice(count + " variations processed - completed.");
		
		LB.notice("Creating master transcript list and collating.");
		
		HashMap<String, Integer> transc_list = new HashMap<String, Integer>();
		
		process_tranc_list_SNV(gsmap, transc_list);
		//process_tranc_list_SNV(gsmap2, transc_list, 1);
		
		process_tranc_list_Indel(gimap, transc_list);
		//process_tranc_list_Indel(gimap2, transc_list, 3);
		
		LB.notice("Transcr list : " +  transc_list.size());
		
		LB.notice("Writing Out results");
				
		FileOut fo = new FileOut(LB, out_file, false);
		Iterator<String> keys = transc_list.keySet().iterator();
		IterableIterator<String> all_keys = new IterableIterator<String>(keys);
		for (String k : all_keys) {  // ESCA-JAVA0049: ignore nesting
			int items = transc_list.get(k);
			if (items > 1) { //something found in both samples.
				
				fo.writeln(k);
				if (gsmap.containsKey(k)) {	
					ArrayList<SNPRecord> t = gsmap.get(k);
					for (SNPRecord sr : t) {
						fo.writeln("\t* " + sr.toString());
						String[] ob = SNPsInRegion.getObsDetails(sr.get_id(), libID1);
						for (String so : ob) {
							fo.writeln("\t   - " + sample1 + "\t" + so);
						}
						ob = SNPsInRegion.getObsDetails(sr.get_id(), libID2);
						for (String so : ob) {
							fo.writeln("\t   - " + sample2 + "\t" + so);
						}
					}
				}
				if (gimap.containsKey(k)) {
					ArrayList<Indel> t = gimap.get(k);
					for (Indel ir : t) {
						fo.writeln("\t* " + ir.toString());
						String[] ob = IndelsInRegion.getObsDetails(ir, libID1);
						for (String so : ob) {
							fo.writeln("\t   - " + sample1 + "\t" + so);
						}
						ob = IndelsInRegion.getObsDetails(ir, libID2);
						for (String so : ob) {
							fo.writeln("\t   - " + sample2 + "\t" + so);
						}
					}
				}
			}
		}
				
		IndelsInRegion.close();
		sir.close();
		fo.close();
		psqlu.close();
		ens.destroy();
		LB.close();
	}
	
}
