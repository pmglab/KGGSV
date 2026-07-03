package edu.sysu.pmglab.internet;


import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.bgzip.BGZIPWriterStream;
import edu.sysu.pmglab.io.livefile.HTTPFile;
import edu.sysu.pmglab.io.reader.HttpReaderStream;
import edu.sysu.pmglab.io.reader.ReaderStream;
import edu.sysu.pmglab.io.writer.WriterStream;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import org.w3c.dom.Document;
import org.w3c.dom.Element;
import org.w3c.dom.NodeList;
import org.w3c.dom.Text;
import org.xml.sax.SAXException;
import edu.sysu.pmglab.io.reader.HttpAPIInputStream;
import javax.net.ssl.HttpsURLConnection;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import javax.xml.parsers.ParserConfigurationException;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.net.SocketException;
import java.net.URL;
import java.net.URLEncoder;
import java.util.List;

public enum NCBIRetriever {
    INSTANCE;


    // ("retinoblastoma"[MeSH Terms] OR "retinoblastoma"[All Fields]) AND "KDM4C"[All Fields]

    public static String[] pubMedIDESearch(String fieldType, DList<String> diseaseNames, DList<String> keyValues,
                                           DList<String> filterValues, int retryTimes, boolean[] succeeded) throws Exception {
        String line = null;
        if (diseaseNames.isEmpty() || keyValues.isEmpty()) {
            return null;
        }
        String[] params = new String[8];
        StringBuilder allParams = new StringBuilder();
        allParams.append(URLEncoder.encode("db", "UTF-8"));
        allParams.append("=");
        allParams.append(URLEncoder.encode("pubmed", "UTF-8"));
        allParams.append("&");
        allParams.append(URLEncoder.encode("term", "UTF-8"));
        allParams.append("=");
        params[0] = "db";
        params[1] = "pubmed";


        int diseaseNameNum = diseaseNames.size();
        int keyValuesNum = keyValues.size();
        StringBuilder diseaseStr = new StringBuilder();
        for (int i = 0; i < diseaseNameNum; i++) {
            String diseaseName = diseaseNames.get(i);
            if (diseaseName == null || diseaseName.trim().isEmpty()) {
                continue;
            }
            if (diseaseName.indexOf(' ') >= 0) {
                diseaseStr.append("(");
                diseaseStr.append(diseaseName.replace(" ", "+").toLowerCase());
                diseaseStr.append(fieldType).append(")");
            } else {
                diseaseStr.append(diseaseName.toLowerCase());
                diseaseStr.append(fieldType);
            }
            diseaseStr.append("+OR+");
        }

        StringBuilder geneStr = new StringBuilder();
        for (int i = 0; i < keyValuesNum; i++) {
            String geneName = keyValues.get(i);
            if (geneName == null || geneName.trim().isEmpty()) {
                continue;
            }
            if (geneName.indexOf(' ') >= 0) {
                geneStr.append("(");
                geneStr.append(geneName.replace(" ", "+"));
                //%20 denotes space
                geneStr.append(fieldType).append(")");
            } else {
                geneStr.append(geneName);
                geneStr.append(fieldType);
            }
            geneStr.append("+OR+");
        }

        StringBuilder filterStr = new StringBuilder();
        if (filterValues != null) {
            int filterValuesNum = filterValues.size();
            for (String filterName : filterValues) {
                if (filterName == null || filterName.trim().isEmpty()) {
                    continue;
                }
                if (filterName.indexOf(' ') >= 0) {
                    //()
                    filterStr.append("(");
                    filterStr.append(filterName.replace(' ', '+'));
                    filterStr.append(fieldType).append(")");
                } else {
                    filterStr.append(filterName);
                    filterStr.append(fieldType);
                }
                filterStr.append("+OR+");
            }
        }


        allParams.append("((");
        allParams.append(diseaseStr.substring(0, diseaseStr.length() - 4));
        allParams.append(")+AND+(");
        allParams.append(geneStr.substring(0, geneStr.length() - 4));
        if (filterStr.length() > 0) {
            allParams.append(")+AND+(");
            allParams.append(filterStr.substring(0, filterStr.length() - 4));
        }
        allParams.append("))");

        params[2] = "term";
        params[3] = "(" + diseaseStr.substring(0, diseaseStr.length() - 4) + ")+AND+(" + geneStr.substring(0, geneStr.length() - 4) + ")";

        allParams.append("&");
        allParams.append(URLEncoder.encode("datetype", "UTF-8"));
        allParams.append("=");
        allParams.append(URLEncoder.encode("edat", "UTF-8"));
        allParams.append("&");
        allParams.append(URLEncoder.encode("retmax", "UTF-8"));
        allParams.append("=");
        allParams.append(URLEncoder.encode("100", "UTF-8"));

        params[4] = "datetype";
        params[5] = "edat";
        params[6] = "retmax";
        params[7] = "100";


        String[] lastRetrievedResults;

        StringBuilder retryInfo = new StringBuilder();
        // System.out.println(allParams);

        int count = 0;

        while ((lastRetrievedResults = retrievePubMedIDs(allParams.toString())) == null) {
            //  while ((lastRetrievedResults = retrievePubMedIDsHttpClient(allParams.toString())) == null) {
            // System.out.print("reconnecting...");
            count++;
            // System.out.print(count + " ");
            if (count > retryTimes) {
                //System.out.println("Connection aborted for gene "+keyValues.toString()+" finally!!");
                succeeded[0] = false;
                break;
            }
        }
        System.out.print("Searching " + keyValues.toString());
        if (succeeded[0]) {
            System.out.println(" succeeded!");
        } else {
            System.out.println(" failed!");
        }
        if (lastRetrievedResults != null) {
            // System.out.println("Successful query!");
        }
        return lastRetrievedResults;
    }

    public final static Logger logger = LoggerFactory.getLogger("KGG_SNV - PubMed Searching");

    //example
    // http://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=%28Spinocerebellar+ataxia[mesh]%29+AND+TGM6[tiab]&datetype=edat&retmax=100
    //http://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=%28Spinocerebellar+ataxia[All%20Fields]%29+AND+TGM6[All%20Fields]&datetype=edat&retmax=100
    public static String[] pubMedIDESearchInTitleAbstract(List<String> diseaseNames, DList<String> keyValues, DList<String> filterValues, int retryTimes) throws Exception {
        String line = null;
        if (diseaseNames.isEmpty() || keyValues.isEmpty()) {
            return null;
        }
        StringBuilder content1 = new StringBuilder();
        content1.append(URLEncoder.encode("db", "UTF-8"));
        content1.append("=");
        content1.append(URLEncoder.encode("pubmed", "UTF-8"));
        content1.append("&");
        content1.append(URLEncoder.encode("term", "UTF-8"));
        content1.append("=");

        int diseaseNameNum = diseaseNames.size();
        int keyValuesNum = keyValues.size();
        StringBuilder diseaseStr = new StringBuilder();
        for (int i = 0; i < diseaseNameNum; i++) {
            String diseaseName = diseaseNames.get(i);
            diseaseName = diseaseNames.get(i);
            if (diseaseName == null || diseaseName.trim().length() == 0) {
                continue;
            }
            if (diseaseName.indexOf(' ') >= 0) {
                //()
                diseaseStr.append("(");
                diseaseStr.append(diseaseName.replace(' ', '+').toLowerCase());
                diseaseStr.append("[tiab])");
            } else {
                diseaseStr.append(diseaseName.toLowerCase());
                diseaseStr.append("[tiab]");
            }
            diseaseStr.append("+OR+");
        }

        StringBuilder geneStr = new StringBuilder();
        for (int i = 0; i < keyValuesNum; i++) {
            String geneName = keyValues.get(i);
            if (geneName == null || geneName.trim().length() == 0) {
                continue;
            }
            if (geneName.indexOf(' ') >= 0) {
                //()
                geneStr.append("(");
                geneStr.append(geneName.replace(' ', '+'));
                geneStr.append("[tiab])");
            } else {
                geneStr.append(geneName);
                geneStr.append("[tiab]");
            }
            geneStr.append("+OR+");
        }
        StringBuilder filterStr = new StringBuilder();
        if (filterValues != null) {
            int filterValuesNum = filterValues.size();
            for (int i = 0; i < filterValuesNum; i++) {
                String filterName = filterValues.get(i);
                if (filterName == null || filterName.trim().length() == 0) {
                    continue;
                }
                if (filterName.indexOf(' ') >= 0) {
                    //()
                    filterStr.append("(");
                    filterStr.append(filterName.replace(' ', '+'));
                    filterStr.append("[tiab])");
                } else {
                    filterStr.append(filterName);
                    filterStr.append("[tiab]");
                }
                filterStr.append("+OR+");
            }
        }

        content1.append("((");
        content1.append(diseaseStr.substring(0, diseaseStr.length() - 4));
        content1.append(")+AND+(");
        content1.append(geneStr.substring(0, geneStr.length() - 4));
        if (filterStr.length() > 0) {
            content1.append(")+AND+(");
            content1.append(filterStr.substring(0, filterStr.length() - 4));
        }
        content1.append("))");

        content1.append("&");
        content1.append(URLEncoder.encode("datetype", "UTF-8"));
        content1.append("=");
        content1.append(URLEncoder.encode("edat", "UTF-8"));
        content1.append("&");
        content1.append(URLEncoder.encode("retmax", "UTF-8"));
        content1.append("=");
        content1.append(URLEncoder.encode("100", "UTF-8"));

        String[] lastRetrievedResults;
        int maxRetry = 10;
        StringBuilder retryInfo = new StringBuilder();
        // System.out.println(content1);

        int count = 0;
        while ((lastRetrievedResults = retrievePubMedIDs(content1.toString())) == null) {
            // System.out.print("reconnecting...");
            count++;
            // System.out.print(count + " ");
            if (count > maxRetry) {
                System.out.println("Connection aborted finally!!");
                break;
            }
        }
        if (lastRetrievedResults != null) {
            // System.out.println("Successful query!");
        }
        return lastRetrievedResults;
    }


    static String[] retrievePubMedIDsWithAllFields(String content1) {
        DList<String> idList = DList.init();
        DocumentBuilderFactory domfac = DocumentBuilderFactory.newInstance();
        try {
            Thread.sleep(6000);

            // URL of CGI-Bin script.
            URL url = new URL("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?");
            //http://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=%28Spinocerebellar+ataxia[mesh]%29+AND+TGM6[tiab]&datetype=edat&retmax=100
            // URL connection channel.
            HttpsURLConnection urlConn = (HttpsURLConnection) url.openConnection();
            // Let the run-time system (RTS) know that we want input.
            urlConn.setDoInput(true);
            // Let the RTS know that we want to do output.
            urlConn.setDoOutput(true);
            // No caching, we want the real thing.
            //urlConn.setUseCaches(false);
            //set timeout time

            urlConn.setConnectTimeout(3000);//
            urlConn.setReadTimeout(3000);
            //System.out.println(content1);

            // Send quest output.
            OutputStreamWriter wr = new OutputStreamWriter(urlConn.getOutputStream());

            System.out.println(url.toString() + content1);
            wr.write(content1);
            wr.flush();
      /*
            BufferedReader rd = new BufferedReader(new InputStreamReader(urlConn.getInputStream()));
            while ((line = rd.readLine()) != null) {
            line = line.trim();
            if (line.length() == 0) {
            continue;
            }
            System.out.println(line);
            }
            rd.close();

       */
            DocumentBuilder dombuilder = domfac.newDocumentBuilder();
            Document doc = dombuilder.parse(urlConn.getInputStream());
            Element root = doc.getDocumentElement();

            NodeList nodes = root.getElementsByTagName("Count");
            if (nodes.getLength() == 1) {
                Element e = (Element) nodes.item(0);
                Text t = (Text) e.getFirstChild();
                if (t == null) {
                    return null;
                } else {
                    int count = Integer.parseInt(t.getNodeValue());
                    if (count == 0) {
                        return idList.toArray(new String[0]);
                    }
                }
            }
      /*
            nodes = root.getElementsByTagName("IdList");
            if (nodes.getLength() == 1) {
            Node item = nodes.item(0);
            for (Node node = item.getFirstChild(); node != null; node = node.getNextSibling()) {
            if (node.getNodeType() == Node.ELEMENT_NODE) {
            if (node.getNodeName().equals("Id")) {
            String name = node.getFirstChild().getNodeValue();
            System.out.println(name);
            }
            }
            }
            }
             *
       */

            nodes = root.getElementsByTagName("Id");
            for (int i = 0; i < nodes.getLength(); i++) {
                Element subNode = (Element) nodes.item(i);
                Text t = (Text) subNode.getFirstChild();
                idList.add(t.getNodeValue());
            }
            // System.out.println(idList.toString());
            return idList.toArray(new String[0]);
        } catch (SocketException ex) {
            System.out.print("Retry ");
            return null;
        } catch (IOException ex) {
            System.out.print("Retry ");
            //ex.printStackTrace();
            return null;
        } catch (ParserConfigurationException ex) {
            return null;
        } catch (SAXException ex) {
            return null;
        } catch (InterruptedException e) {
            throw new RuntimeException(e);
        }

    }

    static String[] retrievePubMedIDs0(String content1) {
        DList<String> idList = DList.init();
        DocumentBuilderFactory domfac = DocumentBuilderFactory.newInstance();
        try {
            Thread.sleep(6000);

            // URL of CGI-Bin script.
            URL url = new URL("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?");
            //http://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=%28Spinocerebellar+ataxia[mesh]%29+AND+TGM6[tiab]&datetype=edat&retmax=100
            // URL connection channel.
            HttpsURLConnection urlConn = (HttpsURLConnection) url.openConnection();
            // Let the run-time system (RTS) know that we want input.
            urlConn.setDoInput(true);
            // Let the RTS know that we want to do output.
            urlConn.setDoOutput(true);
            // No caching, we want the real thing.
            //urlConn.setUseCaches(false);
            //set timeout time

            urlConn.setConnectTimeout(3000);//
            urlConn.setReadTimeout(3000);
            //System.out.println(content1);

            // Send quest output.
            OutputStreamWriter wr = new OutputStreamWriter(urlConn.getOutputStream());

            System.out.println(url.toString() + content1);
            wr.write(content1);

            wr.flush();
      /*
            BufferedReader rd = new BufferedReader(new InputStreamReader(urlConn.getInputStream()));
            while ((line = rd.readLine()) != null) {
            line = line.trim();
            if (line.length() == 0) {
            continue;
            }
            System.out.println(line);
            }
            rd.close();

       */
            DocumentBuilder dombuilder = domfac.newDocumentBuilder();
            Document doc = dombuilder.parse(urlConn.getInputStream());
            Element root = doc.getDocumentElement();

            NodeList nodes = root.getElementsByTagName("Count");
            if (nodes.getLength() == 1) {
                Element e = (Element) nodes.item(0);
                Text t = (Text) e.getFirstChild();
                if (t == null) {
                    return null;
                } else {
                    int count = Integer.parseInt(t.getNodeValue());
                    if (count == 0) {
                        return idList.toArray(new String[0]);
                    }
                }
            }
      /*
            nodes = root.getElementsByTagName("IdList");
            if (nodes.getLength() == 1) {
            Node item = nodes.item(0);
            for (Node node = item.getFirstChild(); node != null; node = node.getNextSibling()) {
            if (node.getNodeType() == Node.ELEMENT_NODE) {
            if (node.getNodeName().equals("Id")) {
            String name = node.getFirstChild().getNodeValue();
            System.out.println(name);
            }
            }
            }
            }
             *
       */

            nodes = root.getElementsByTagName("Id");
            for (int i = 0; i < nodes.getLength(); i++) {
                Element subNode = (Element) nodes.item(i);
                Text t = (Text) subNode.getFirstChild();
                idList.add(t.getNodeValue());
            }
            // System.out.println(idList.toString());
            return idList.toArray(new String[0]);
        } catch (SocketException ex) {
            System.out.print("Retry ");
            return null;
        } catch (IOException ex) {
            System.out.print("Retry ");
            //ex.printStackTrace();
            return null;
        } catch (ParserConfigurationException ex) {
            return null;
        } catch (SAXException ex) {
            return null;
        } catch (InterruptedException e) {
            throw new RuntimeException(e);
        }

    }

    static String[] retrievePubMedIDs(String content1) {

        try {
            Thread.sleep(6000);

//            URL url = new URL("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + content1);
//
//
//            URLConnection urlConn = url.openConnection();
//            // Let the run-time system (RTS) know that we want input.
//            urlConn.setDoInput(true);
//            // Let the RTS know that we want to do output.
//            urlConn.setDoOutput(true);
//            // No caching, we want the real thing.
//            //urlConn.setUseCaches(false);
//            //set timeout time
//
//            urlConn.setConnectTimeout(30000);//
//            urlConn.setReadTimeout(30000);
            //System.out.println(url.toString() );
            DList<String> idList = DList.init();
            String urlString = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + content1;
            //System.out.println(urlString);
            // try (ReaderStream reader = new ReaderStream(new HttpReaderStream(new HTTPFile(new URL(urlString))))) {
            try (ReaderStream reader = new ReaderStream(new HttpAPIInputStream(urlString))) {
                Bytes cache = null;

                int entriesSearched = 0;
                cache = reader.readline();
                // read each line and write to file
                while ((cache = reader.readline()) != null) {
                    String line = cache.toString();
                    if (line.contains("<Count>")) {
                        line = line.replaceAll("[^\\d.]", "");
                        // snpDBcount = Integer.parseInt(line);
                    }
                    if (line.contains("<Id>")) {
                        //line1 = line1.replace("<Id>", "");
                        //line1 = line1.replace("</Id>", "");

                        line = line.replaceAll("[^\\d.]", "");
                        entriesSearched++;

                        //writeFile(line1 + System.lineSeparator(), file1);
                        idList.add(line.trim());
                    }
                }
            }

            // System.out.println(idList.toString());
            return idList.toArray(new String[0]);
        } catch (SocketException ex) {
            //System.out.print(". ");
            return null;
        } catch (IOException ex) {
            //System.out.print("Retry ");
            //ex.printStackTrace();
            return null;
        } catch (InterruptedException e) {
            throw new RuntimeException(e);
        }

    }

//    static String[] retrievePubMedIDsHttpClient(String content1) {
//        DList<String> idList = DList.init();
//        DocumentBuilderFactory domfac = DocumentBuilderFactory.newInstance();
//        HttpClient client = null;
//        try {
//            Thread.sleep(6000);
//            client = HttpClient.newBuilder()
//                    .version(HttpClient.Version.HTTP_2)
//                    .connectTimeout(Duration.ofSeconds(30))
//                    .build();
//
//            HttpRequest request = HttpRequest.newBuilder()
//                    .uri(URI.create("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + content1))
//                    .GET()
//                    .timeout(Duration.ofSeconds(30))
//                    .build();
//
//            HttpResponse<InputStream> response = client.send(request, HttpResponse.BodyHandlers.ofInputStream());
//            //System.out.println(response.body());
//
//            //http://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=%28Spinocerebellar+ataxia[mesh]%29+AND+TGM6[tiab]&datetype=edat&retmax=100
//
//
//            DocumentBuilder builder = domfac.newDocumentBuilder();
//            Document doc = builder.parse(response.body());
//            Element root = doc.getDocumentElement();
//
//            NodeList nodes = root.getElementsByTagName("Count");
//            if (nodes.getLength() == 1) {
//                Element e = (Element) nodes.item(0);
//                Text t = (Text) e.getFirstChild();
//                if (t == null) {
//                    return null;
//                } else {
//                    int count = Integer.parseInt(t.getNodeValue());
//                    if (count == 0) {
//                        return idList.toArray(new String[0]);
//                    }
//                }
//            }
//      /*
//            nodes = root.getElementsByTagName("IdList");
//            if (nodes.getLength() == 1) {
//            Node item = nodes.item(0);
//            for (Node node = item.getFirstChild(); node != null; node = node.getNextSibling()) {
//            if (node.getNodeType() == Node.ELEMENT_NODE) {
//            if (node.getNodeName().equals("Id")) {
//            String name = node.getFirstChild().getNodeValue();
//            System.out.println(name);
//            }
//            }
//            }
//            }
//             *
//       */
//
//            nodes = root.getElementsByTagName("Id");
//            for (int i = 0; i < nodes.getLength(); i++) {
//                Element subNode = (Element) nodes.item(i);
//                Text t = (Text) subNode.getFirstChild();
//                idList.add(t.getNodeValue());
//            }
//
//            // System.out.println(idList.toString());
//            return idList.toArray(new String[0]);
//        } catch (Exception ex) {
//            System.out.print("Retry ");
//            //ex.printStackTrace();
//            return null;
//        } finally {
////            if (client != null) {
////                client.close();
////            }
//        }
//
//    }
}
