--
-- The data of the tests are removed, with the files of their indexes.
--
set client_min_messages = warning;

select sachem.remove_index('molecules_config');
drop index molecules_index;
select index_name from sachem.configuration;

-- a vacuum of a table with an index of the access method removes the files that no index has any more
create index molecules_index on molecules using sachem (molfile);
vacuum molecules;

drop table molecules;
drop table queries;
