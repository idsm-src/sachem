package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.nio.file.Paths;
import org.apache.lucene.index.SegmentCommitInfo;
import org.apache.lucene.index.SegmentInfos;
import org.apache.lucene.store.Directory;
import org.apache.lucene.store.FSDirectory;



public class IndexInfo
{
    static class SegmentInfo
    {
        public String name;
        public int molecules;
        public int deletes;
        public long size;

        public SegmentInfo(SegmentCommitInfo segment) throws IOException
        {
            this.name = segment.info.name;
            this.molecules = segment.info.maxDoc() - segment.getDelCount();
            this.deletes = segment.getDelCount();
            this.size = segment.sizeInBytes();
        }
    }


    public static SegmentInfo[] getSegmentInfos(String path) throws IOException
    {
        try(Directory folder = FSDirectory.open(Paths.get(path)))
        {
            return getSegmentInfos(folder);
        }
    }


    /* the segments of an index of an access method whose files are in the pages of the relation of the handle */
    public static SegmentInfo[] getSegmentInfos(long relation) throws IOException
    {
        try(Directory folder = PageDirectory.open(relation))
        {
            return getSegmentInfos(folder);
        }
    }


    private static SegmentInfo[] getSegmentInfos(Directory folder) throws IOException
    {
        SegmentInfos infos = SegmentInfos.readLatestCommit(folder);
        SegmentInfo[] result = new SegmentInfo[infos.size()];

        int i = 0;

        for(SegmentCommitInfo info : infos)
            result[i++] = new SegmentInfo(info);

        return result;
    }
}
