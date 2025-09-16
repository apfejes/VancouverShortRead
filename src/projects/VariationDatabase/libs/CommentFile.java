package src.projects.VariationDatabase.libs;

import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;


/**
 * A class for processing keywords intended for insertion into the Variation Database.
 * @author afejes
 * @version $Revision: 3313 $
 */

public class CommentFile {

	private Log_Buffer LB = null;
	private FileIn fi = null;
	
	public CommentFile(Log_Buffer log_buffer, String filename) {
		LB = log_buffer;
		fi = new FileIn(LB, filename, "", true);	
	}
	
	public void close() {
		fi.close();
	}
	
	
	public String readfile() {
		StringBuffer sb = new StringBuffer(1);
		String[] line = new String[1];
		boolean cont = true;
		while (cont) {
			line = fi.get_next();
			if (line == null) {
				cont = false;
			} else {
				if (sb.length() > 0 && sb.charAt(sb.length()-1) != ' ') { 
					sb.append(" "); 
				}	
				for(String s : line){
					sb.append(s.replaceAll("'", "''"));
				}
			}
		}
		
		return sb.toString();
	}
	
	
}
