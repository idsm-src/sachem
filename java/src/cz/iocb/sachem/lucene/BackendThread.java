package cz.iocb.sachem.lucene;

import java.io.IOException;
import java.io.InterruptedIOException;
import java.util.concurrent.Callable;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.FutureTask;
import java.util.concurrent.ThreadFactory;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.locks.LockSupport;
import java.util.function.BooleanSupplier;



/*
 * The thread of the backend, the one that has started the JVM and calls into it, is the only one that may call the
 * database: its functions keep their state in the process and report their failures by jumps that only that thread can
 * take. Lucene, however, writes the files of an index by the threads that index it, and the database writes the files
 * of an index of the access method into the pages of its relation (see RelationPages). So a thread that needs the
 * database asks the thread of the backend by a request, which that thread serves while it waits for an operation that
 * other threads do for it, and waits for the request to be served. (The pages are read without the database, from the
 * files of the relation mapped into memory.)
 *
 * Every operation that other threads take part in is therefore run by run(): the thread of the backend hands it over
 * to a helper thread and serves the requests until it is done, so that it never waits inside Lucene for a thread that
 * waits for it. An operation that only queues work for other threads, like the adding of a molecule, serves the
 * requests that wait whenever it is called (serve) and while it waits itself (await).
 *
 * A request is served in microseconds, whereas waking a sleeping thread takes about as long again, twice for every
 * request: so the thread of the backend and a thread waiting for its request spin a while before they sleep.
 */
public final class BackendThread
{
    /* an action that needs the database */
    @FunctionalInterface
    interface Action<T>
    {
        T run() throws IOException;
    }


    /* a request of another thread that the thread of the backend serves */
    private static final class Request<T> implements Runnable
    {
        private final Action<T> action;
        private T result;
        private Throwable failure;
        private volatile boolean done = false;
        private volatile Thread waiter = null;


        private Request(Action<T> action)
        {
            this.action = action;
        }


        @Override
        public void run()
        {
            try
            {
                result = perform(action);
            }
            catch(Throwable e)
            {
                failure = e;
            }

            done = true;

            Thread thread = waiter;

            if(thread != null)
                LockSupport.unpark(thread);
        }


        private T await() throws IOException
        {
            long start = System.nanoTime();

            while(!done && System.nanoTime() - start < spinTime)
                Thread.onSpinWait();

            if(!done)
            {
                waiter = Thread.currentThread();

                while(!done)
                    LockSupport.park(this);
            }

            if(failure instanceof IOException)
                throw new IOException(failure.getMessage(), failure);
            else if(failure instanceof RuntimeException)
                throw (RuntimeException) failure;
            else if(failure instanceof Error)
                throw (Error) failure;
            else if(failure != null)
                throw new IOException(failure);

            return result;
        }
    }


    /* how long a thread spins before it sleeps while it waits, in nanoseconds */
    private static final long spinTime = TimeUnit.MICROSECONDS.toNanos(Integer.getInteger("sachem.spinMicros", 50));

    /* how long the thread of the backend sleeps at most before it looks whether it is done, in nanoseconds */
    private static final long sleepTime = TimeUnit.MILLISECONDS.toNanos(10);

    /* what wakes the thread of the backend when an operation is done */
    private static final Runnable wakeup = () -> {
    };

    private static final ConcurrentLinkedQueue<Runnable> requests = new ConcurrentLinkedQueue<Runnable>();

    private static final ThreadFactory threadFactory = new ThreadFactory()
    {
        @Override
        public Thread newThread(Runnable r)
        {
            Thread t = Executors.defaultThreadFactory().newThread(r);
            t.setName("sachem helper");
            t.setDaemon(true);
            return t;
        }
    };

    private static final ExecutorService helpers = Executors.newCachedThreadPool(threadFactory);

    private static volatile Thread backend = null;

    /* set while the thread of the backend sleeps or is about to: who queues a request wakes it then */
    private static volatile boolean sleeping = false;


    private BackendThread()
    {
    }


    /* called by the backend from its thread when it has started the JVM */
    public static void attach()
    {
        backend = Thread.currentThread();
    }


    static boolean isBackend()
    {
        return Thread.currentThread() == backend;
    }


    private static void submit(Runnable request)
    {
        requests.add(request);

        if(sleeping)
            LockSupport.unpark(backend);
    }


    /*
     * Runs an action that needs the database on the thread of the backend: at once when the calling thread is that
     * thread, otherwise by a request that the calling thread waits for.
     */
    static <T> T call(Action<T> action) throws IOException
    {
        if(Thread.currentThread() == backend)
            return perform(action);

        Request<T> request = new Request<T>(action);
        submit(request);

        return request.await();
    }


    /*
     * Runs an operation that other threads may take part in: it is run by a helper thread, while the thread of the
     * backend serves the requests that the threads of the operation make, until the operation is done. Called by any
     * other thread, the operation is run by that thread.
     */
    public static <T> T run(Callable<T> operation) throws Exception
    {
        if(Thread.currentThread() != backend)
            return operation.call();

        FutureTask<T> task = new FutureTask<T>(operation)
        {
            @Override
            protected void done()
            {
                submit(wakeup);
            }
        };

        helpers.execute(task);

        while(!task.isDone())
        {
            Runnable request = next(sleepTime);

            if(request != null)
                request.run();
        }

        try
        {
            return task.get();
        }
        catch(ExecutionException e)
        {
            Throwable cause = e.getCause();

            if(cause instanceof Exception)
                throw (Exception) cause;
            else if(cause instanceof Error)
                throw (Error) cause;
            else
                throw e;
        }
    }


    /* runs an operation by run(), for one that throws no checked exception but an IOException */
    static <T> T runIO(Callable<T> operation) throws IOException
    {
        try
        {
            return run(operation);
        }
        catch(IOException | RuntimeException e)
        {
            throw e;
        }
        catch(Exception e)
        {
            throw new IOException(e);
        }
    }


    /* serves the requests that wait now, without waiting for more; called by the thread of the backend only */
    static void serve()
    {
        for(Runnable request = requests.poll(); request != null; request = requests.poll())
            request.run();
    }


    /*
     * Waits until the condition holds, serving the requests meanwhile. The condition is tested again after every
     * request and at least every millisecond.
     */
    static void await(BooleanSupplier condition)
    {
        while(!condition.getAsBoolean())
        {
            Runnable request = next(TimeUnit.MILLISECONDS.toNanos(1));

            if(request != null)
                request.run();
        }
    }


    /*
     * Takes the next request, waiting for it at most the given time: spinning first, then sleeping. Returns null when
     * none has come.
     */
    private static Runnable next(long timeout)
    {
        Runnable request = requests.poll();

        if(request != null)
            return request;

        long start = System.nanoTime();

        while(System.nanoTime() - start < spinTime)
        {
            Thread.onSpinWait();

            if((request = requests.poll()) != null)
                return request;
        }

        sleeping = true;

        try
        {
            if((request = requests.poll()) != null)
                return request;

            LockSupport.parkNanos(timeout);

            return requests.poll();
        }
        finally
        {
            sleeping = false;
        }
    }


    /*
     * Performs an action on the thread of the backend. Once the query is to be cancelled, an action fails at once, so
     * that the operation ends at its next read or write, and the backend cancels the query when the operation has
     * ended: the database does not cancel it while it reads or writes the pages for the JVM.
     */
    private static <T> T perform(Action<T> action) throws IOException
    {
        if(RelationPages.isQueryCancelled())
            throw new InterruptedIOException("the query is being cancelled");

        return action.run();
    }
}
