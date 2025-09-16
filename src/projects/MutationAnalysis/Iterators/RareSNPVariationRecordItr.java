package src.projects.MutationAnalysis.Iterators;

import java.util.ArrayList;
import java.util.Iterator;

import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.VariationRecord;

public class RareSNPVariationRecordItr implements VariationItrInterface, Iterator<VariationRecord> {

	private static Log_Buffer LB;
	private ArrayList <VariationRecord> buffer;
	private FileIn fileHandler;
	private long lineNumber;
	private String header;
	private String inputFile;
	public RareSNPVariationRecordItr(Log_Buffer LB, String file){
		RareSNPVariationRecordItr.LB = LB;
		buffer = new ArrayList <VariationRecord> ();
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
		
		VariationRecord vr = next();
		if (vr == null){
			return false;
		}
		
		buffer.add(vr);
		return true;
	}

	@Override
	public VariationRecord next() {
		if (buffer.size() > 0){
			VariationRecord vr = buffer.get(0);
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
			 * rare variation format (used in NBL analysis)
			 *	#id	chr	position	alt	canonical	frequency_in_target_samples	frequency_in_1000genome_samples	frequency_in_control_samples	dnsnp_p_value	control_p_value	mutated_1000genome	mutated_control_samples	mutated_samples	mutated_libs_num	snp_type	control_samples_with_observed_snv_in_BAM	Observed_snvs_in_control_pvalue
			 *	-1	7	134837023	C	T	0.1	0.0	0.0	0.0	0.0	0	0	HS1798,GS000001584	2	unknown	0	0.0
			 */
			
			if (line.length != 17){
				LB.error("error in germline format: expecting 12 fields seeing " + line.length + " in line " + lineNumber );
				LB.die();
			}
			String rest = line[5];
			for (int i=6; i<17; i++){
				if (i == 2){
					continue;
				}
				rest += "\t" + line[i];
			}
			
			return new VariationRecord('S', line[1], Integer.valueOf(line[0]), Integer.valueOf(line[2]), 
					Integer.valueOf(line[2]), line[3], line[4], line[12], 
					SNP_TYPE.UNKNOWN, -1, -1, rest);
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
	public Iterator<VariationRecord> iterator() {
		// TODO Auto-generated method stub
		return new RareSNPVariationRecordItr(LB, inputFile);
	}

	@Override
	public void remove() {
		// TODO Auto-generated method stub
		
	}

}
