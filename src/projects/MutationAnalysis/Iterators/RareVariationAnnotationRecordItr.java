package src.projects.MutationAnalysis.Iterators;

import java.util.ArrayList;
import java.util.Iterator;

import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.MutationAnalysis.objects.AnnotationSummary;
import src.projects.MutationAnalysis.objects.VariationAnnotationRecord;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.VariationRecord;

public class RareVariationAnnotationRecordItr implements VariationAnnotationItrInterface, Iterator<VariationAnnotationRecord> {

	private static Log_Buffer LB;
	private ArrayList <VariationAnnotationRecord> buffer;
	private FileIn fileHandler;
	private long lineNumber;
	private String header;
	private String inputFile;
	public RareVariationAnnotationRecordItr(Log_Buffer LB, String file){
		RareVariationAnnotationRecordItr.LB = LB;
		buffer = new ArrayList <VariationAnnotationRecord> ();
		fileHandler = new FileIn (LB, file, "\t", true);
		lineNumber = 0;
		header = null;
		inputFile = file;
		
	}

	@Override
	public boolean hasNext() {
		if (buffer.size() > 0){
			return true;
		}
		
		VariationAnnotationRecord vr = next();
		if (vr == null){
			return false;
		}
		
		buffer.add(vr);
		return true;
	}

	@Override
	public VariationAnnotationRecord next() {
		if (buffer.size() > 0){
			VariationAnnotationRecord vr = buffer.get(0);
			buffer.remove(0);
			return vr;
		}
		
		//read the next variation;
		String line [];
		while ((line = fileHandler.get_next())!=null){
			lineNumber ++;
			if (line[0].startsWith("#")){
				header = Utils.stringArrayToString(line, "\t");
				continue;
			}
			/**
			 * rare annotation format (used in NBL analysis)
			#type	#id	chr	position	alt	canonical	frequency_in_target_samples	frequency_in_1000genome_samples	frequency_in_control_samples	dnsnp_p_value	control_p_value	mutated_1000genome	mutated_control_samples	mutated_samples	mutated_libs_num	snp_type	control_samples_with_observed_snv_in_BAM	Observed_snvs_in_control_pvalue	id:chr|start|end:name:displayId
			S	1	-1	1500787	1500787	A	G	GS000001581,HS1783	2	unknown	0.1	0.0	0.0	0.0	0.0	0	0	GS000001581,HS1783	2	unknown	0	0.0	4617531:1|1477052|1510262:GENE:SSU72	5260214:1|1500296|1509857:INTRON:SSU72_1	5260215:1|1500296|1509857:INTRON:SSU72_3	5260216:1|1500296|1509857:INTRON:SSU72_4	4593627:1|1478559|1510262:GENE:SSU72	4573442:1|1497731|1510262:GENE:SSU72
						 * #var_type chr id    start end alt     canonical       mutated_libs	mutate_libs_count	frequency_in_target_samples     frequency_in_1000genome_samples p_value mutated_1000genome      snp_type
			 * S	Y	-1      8687693 	8687693  A       T       HS1796  1   nsyn   0.05    0.0     0.0     0       unknown

			 */
			if (line.length < 14){
				LB.error("error in rare format: expecting 12 fields seeing " + line.length + " in line " + lineNumber );
				LB.die();
			}
			SNP_TYPE st = SNP_TYPE.UNKNOWN;
			if (line[9].toLowerCase().equals("nc")){
				st = SNP_TYPE.NON_CODING;
			} else if (line[9].toLowerCase().equals("syn")){
				st = SNP_TYPE.SYNOUNYMOUS;
			} else if (line[9].toLowerCase().equals("nsyn")){
				st = SNP_TYPE.NON_SYNOUNYMOUS;
			}
			String rest = line[10];
			for (int i=11; i<=21;i++){
				rest += "\t" + line[i];
			}
			VariationRecord vr = new VariationRecord(line[0].charAt(0), line[1], 
					Integer.valueOf(line[2]), Integer.valueOf(line[3]), Integer.valueOf(line[4]), line[5], line[6], line[7], 
					st, -1, -1, rest);
			
			ArrayList <AnnotationSummary> annList = new ArrayList <AnnotationSummary> ();
			for (int k=22; k<line.length; k++) {
				if (line[k].length() < 1) {
					continue;
				}
				//id + ":" + chr +"|" + start + "|" + end + ":" + name + ":" + displayId
				String [] anItem = line[k].split(":");
				int id = Integer.valueOf(anItem[0]);
				String [] range = anItem[1].split("\\|");
				String chr = range[0];
				int start = Integer.valueOf(range[1]);
				int end = Integer.valueOf(range[2]);
				String name = anItem[2];
				String displayId = "";
				/**
				 * some displayId's contain ':'
				 */
				for (int j=3;j<anItem.length;j++) {
					if (displayId.length() == 0) {
						displayId = anItem[j];
					} else {
						displayId += ":" + anItem[j];
					}
				}
				annList.add(new AnnotationSummary (id, chr, start, end, name, displayId));
			}
			return new VariationAnnotationRecord(vr, annList);

		}
		fileHandler.close();
		return null;
	}

	public void close(){
		fileHandler.close();
	}

	@Override
	public String getHeader() {
		return header;
	}

	@Override
	public Iterator<VariationAnnotationRecord> iterator() {
		// TODO Auto-generated method stub
		return new RareVariationAnnotationRecordItr(LB, inputFile);
	}

	@Override
	public void remove() {
		// TODO Auto-generated method stub
		
	}

}
